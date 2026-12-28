"""Safeguards for long GPU jobs on the shared workstation (RTX 3090, 16 GB RAM).

After the 2026-12-07 freeze (CUDA "unknown error", then a hard hang with no
bugcheck, while a 48-replica PyTorch run shared the machine with ten CPU
workers) every long GPU job goes through this guard:

* **one GPU job at a time**: an exclusive lock file; a second job refuses to start
  (two CUDA processes on this card have already ended in ILLEGAL_ADDRESS). A lock left by a
  crash is removed when its process is gone, or when the process that now has its number
  started after the lock was written;
* **thermal pause**: nvidia-smi is polled at most every ``poll_s`` seconds; above
  ``max_temp`` C the job sleeps (holding its state) until the card is back to
  ``resume_temp`` C;
* **duty cycle**: after each block of work the job idles so the GPU is busy at most
  ``duty`` of the wall time, which lowers sustained power and heat without admin
  rights (``nvidia-smi -pl`` needs an elevated shell);
* **memory clock check**: this card's GDDR6X fails under memory-heavy load at the
  stock 9751 MHz (2026-12-07 tests) and holds at 9501 MHz. The cap
  (``nvidia-smi -lmc 405,9501`` in an admin shell) resets on reboot, so the job
  stops if the memory clock runs above ``max_mem_clock``;
* **power watch**: if the board draws more than ``max_power`` W the duty cycle is
  tightened for the rest of the run.

The PC has two cards since 2026-12-24. ``device`` ("cuda:1") names the torch device the job
runs on; the guard then watches that card (found by UUID, since torch and nvidia-smi may number
cards differently) and takes that card's own lock. Without it, everything refers to GPU 0, the
RTX 3090, as before. The memory-clock cap is set for the 3090; the RTX 2060 never reaches it.

Use::

    guard = GpuGuard.from_env(log=print)   # CHROMATIN_GPU_DUTY etc. override defaults
    with guard:                             # takes the lock
        ... guard.tick() between blocks of GPU work ...
"""
import os
import subprocess
import sys
import time

LOCK_PATH = os.path.join(os.environ.get("LOCALAPPDATA") or os.path.expanduser("~"), "chromatin-gpu.lock")


def smi_id(device):
    """nvidia-smi identifier of a torch device: its UUID, or "0" when none is given."""
    if device is None:
        return "0"
    import torch
    uuid = str(torch.cuda.get_device_properties(torch.device(device)).uuid)
    return uuid if uuid.startswith("GPU-") else "GPU-" + uuid


def query_gpu(gpu="0"):
    """(temperature C, power W, memory clock MHz) of one GPU, or None if nvidia-smi is unavailable."""
    try:
        out = subprocess.run(["nvidia-smi", "--query-gpu=temperature.gpu,power.draw,clocks.mem",
                              "--format=csv,noheader,nounits", "-i", gpu],
                             capture_output=True, text=True, timeout=15).stdout.strip()
        t, p, m = (float(v) for v in out.split(","))
        return t, p, m
    except Exception:
        return None


def smi_id_of_index_0():
    """UUID of nvidia-smi's GPU 0 ("" if unavailable)."""
    try:
        return subprocess.run(["nvidia-smi", "--query-gpu=uuid", "--format=csv,noheader", "-i", "0"],
                              capture_output=True, text=True, timeout=15).stdout.strip()
    except Exception:
        return ""


class MemoryClockTooHigh(RuntimeError):
    pass


def _pid_alive(pid):
    if pid <= 0:
        return False
    if sys.platform == "win32":
        out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/NH"], capture_output=True, text=True).stdout
        return str(pid) in out
    try:
        os.kill(pid, 0)
        return True
    except OSError:
        return False


# A lock written this long before its holder's process started was not written by that process.
PID_REUSE_MARGIN_S = 10.0


def _pid_started(pid):
    """Wall-clock time (seconds since 1970) at which process ``pid`` started, or None if unknown."""
    try:
        if sys.platform == "win32":
            import ctypes
            from ctypes import wintypes

            kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
            kernel32.OpenProcess.restype = wintypes.HANDLE
            kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
            kernel32.GetProcessTimes.restype = wintypes.BOOL
            kernel32.GetProcessTimes.argtypes = [wintypes.HANDLE] + [ctypes.POINTER(wintypes.FILETIME)] * 4
            kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
            handle = kernel32.OpenProcess(0x1000, False, int(pid))      # PROCESS_QUERY_LIMITED_INFORMATION
            if not handle:
                return None
            try:
                created, ended, kernel, user = (wintypes.FILETIME() for _ in range(4))
                if not kernel32.GetProcessTimes(handle, ctypes.byref(created), ctypes.byref(ended),
                                                ctypes.byref(kernel), ctypes.byref(user)):
                    return None
            finally:
                kernel32.CloseHandle(handle)
            ticks = (created.dwHighDateTime << 32) | created.dwLowDateTime    # 100 ns since 1601
            return (ticks - 116444736000000000) / 1e7
        with open(f"/proc/{int(pid)}/stat") as handle:
            fields = handle.read().rsplit(")", 1)[1].split()      # the name may hold spaces and brackets
        with open("/proc/stat") as handle:
            boot = next(float(line.split()[1]) for line in handle if line.startswith("btime"))
        return boot + float(fields[19]) / os.sysconf("SC_CLK_TCK")     # field 22: start, in ticks since boot
    except Exception:
        return None


def _lock_predates_process(lock_path, pid):
    """True if the lock file is older than the process that now has its number.

    A crash leaves the lock behind, and the operating system hands the number to a later, unrelated
    process; the lock then looks held for as long as that process lives (2026-12-26: a study worker
    had the number of a GPU job that died with the PC). The job that wrote a lock was running
    before it wrote it, so a process that started after the file was written cannot be its owner.
    When either time is unknown the lock counts as held, as before.
    """
    started = _pid_started(pid)
    try:
        written = os.path.getmtime(lock_path)
    except OSError:
        return False
    return started is not None and started > written + PID_REUSE_MARGIN_S


class GpuBusy(RuntimeError):
    pass


class GpuGuard:
    def __init__(self, *, duty=0.8, max_temp=80.0, resume_temp=70.0, max_power=330.0, max_mem_clock=9501.0, poll_s=20.0,
                 lock=True, log=print, sync=None, device=None):
        self.duty, self.max_temp, self.resume_temp = float(duty), float(max_temp), float(resume_temp)
        self.max_power, self.poll_s, self.lock, self.log = float(max_power), float(poll_s), lock, log
        self.max_mem_clock = float(max_mem_clock)
        self.gpu = smi_id(device)
        self.lock_path = LOCK_PATH
        if self.gpu not in ("0", smi_id_of_index_0()):      # GPU 0 keeps the original lock name
            self.lock_path = LOCK_PATH.replace(".lock", f"-{self.gpu[-12:]}.lock")
        self.sync = sync                  # callable that waits for queued GPU work (torch.cuda.synchronize)
        self._last_tick = None
        self._last_poll = float("-inf")
        self._held = False
        self.paused_s = 0.0
        self.idle_s = 0.0
        self.max_seen = (0.0, 0.0)

    @classmethod
    def from_env(cls, **kw):
        env = {"duty": "CHROMATIN_GPU_DUTY", "max_temp": "CHROMATIN_GPU_MAX_TEMP",
               "resume_temp": "CHROMATIN_GPU_RESUME_TEMP", "max_power": "CHROMATIN_GPU_MAX_POWER",
               "max_mem_clock": "CHROMATIN_GPU_MAX_MEM_CLOCK"}
        for k, v in env.items():
            if v in os.environ and k not in kw:
                kw[k] = float(os.environ[v])
        if "sync" not in kw:
            try:
                import torch
                if torch.cuda.is_available():
                    device = kw.get("device")
                    kw["sync"] = lambda: torch.cuda.synchronize(device)
            except ImportError:
                pass
        return cls(**kw)

    # ------------------------------------------------------------------ lock
    def __enter__(self):
        if self.lock:
            self._acquire()
        self._last_tick = time.monotonic()
        return self

    def __exit__(self, *exc):
        self.release()
        return False

    def _acquire(self):
        while True:
            try:
                fd = os.open(self.lock_path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, str(os.getpid()).encode())
                os.close(fd)
                self._held = True
                return
            except FileExistsError:
                try:
                    pid = int(open(self.lock_path).read().strip() or 0)
                except (OSError, ValueError):
                    pid = 0
                reused = False
                if _pid_alive(pid) and pid != os.getpid():
                    reused = _lock_predates_process(self.lock_path, pid)
                    if not reused:
                        raise GpuBusy(f"another GPU job (pid {pid}) holds {self.lock_path}; run one GPU job at a time")
                os.remove(self.lock_path)          # stale lock from a crash
                self.log(f"gpu_guard: removed stale lock of pid {pid}"
                         + (" (that number now belongs to a process started after the lock was written)" if reused else ""))

    def release(self):
        if self._held:
            try:
                os.remove(self.lock_path)
            except OSError:
                pass
            self._held = False

    # ------------------------------------------------------------------ pacing
    def tick(self):
        """Call between blocks of GPU work (each a few seconds long at most).

        Paced on the monotonic clock: a time-server correction that set the wall clock back 1.3 s
        inside a block gave a negative rest here and ended a refit (2026-12-28).
        """
        now = time.monotonic()
        if self._last_tick is None:
            self._last_tick = now
            return
        if self.sync is not None:
            self.sync()
            now = time.monotonic()
        busy = now - self._last_tick
        if 0 < self.duty < 1:
            rest = busy * (1 - self.duty) / self.duty
            time.sleep(rest)
            self.idle_s += rest
        if now - self._last_poll >= self.poll_s:
            self._last_poll = now
            self._check()
        self._last_tick = time.monotonic()

    def _check(self):
        q = query_gpu(self.gpu)
        if q is None:
            return
        t, p, m = q
        if m > self.max_mem_clock:
            raise MemoryClockTooHigh(f"GPU memory clock {m:.0f} MHz > {self.max_mem_clock:.0f} MHz: run "
                                     "'nvidia-smi -lmc 405,9501' in an admin shell (it resets on reboot)")
        self.max_seen = (max(self.max_seen[0], t), max(self.max_seen[1], p))
        if p > self.max_power and self.duty > 0.5:
            self.duty = max(0.5, self.duty - 0.1)
            self.log(f"gpu_guard: {p:.0f} W > {self.max_power:.0f} W, duty cycle now {self.duty:.2f}")
        if t >= self.max_temp:
            self.log(f"gpu_guard: {t:.0f} C >= {self.max_temp:.0f} C, pausing until {self.resume_temp:.0f} C")
            t0 = time.monotonic()
            while True:
                time.sleep(15)
                q = query_gpu(self.gpu)
                if q is None or q[0] <= self.resume_temp or time.monotonic() - t0 > 1800:
                    break
            self.paused_s += time.monotonic() - t0
            self.log(f"gpu_guard: resumed after {time.monotonic() - t0:.0f}s")

    def summary(self):
        return dict(duty=self.duty, paused_s=round(self.paused_s), idle_s=round(self.idle_s),
                    max_temp_seen=self.max_seen[0], max_power_seen=self.max_seen[1])
