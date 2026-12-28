"""The lock of tools/calibration/gpu_guard.py: one GPU job at a time, and no lock left by a crash is honoured."""
import os
import subprocess
import sys
import tempfile
import time
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "calibration"))

import gpu_guard  # noqa: E402


def _guard(path, log):
    guard = gpu_guard.GpuGuard(log=log)
    guard.lock_path = path
    return guard


class GpuLock(unittest.TestCase):
    def setUp(self):
        self.folder = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.folder.name, "gpu.lock")
        self.lines = []
        self.other = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(60)"])

    def tearDown(self):
        self.other.kill()
        self.other.wait()
        self.folder.cleanup()

    def _write(self, pid, age=0.0):
        with open(self.path, "w") as handle:
            handle.write(str(pid))
        stamp = time.time() - age
        os.utime(self.path, (stamp, stamp))

    def test_a_running_job_that_wrote_the_lock_keeps_it(self):
        time.sleep(0.2)
        self._write(self.other.pid)                 # written after that process started
        with self.assertRaises(gpu_guard.GpuBusy):
            _guard(self.path, self.lines.append).__enter__()
        self.assertTrue(os.path.exists(self.path))

    def test_a_lock_older_than_the_process_with_its_number_is_stale(self):
        if gpu_guard._pid_started(self.other.pid) is None:
            self.skipTest("the start time of a process cannot be read on this platform")
        self._write(self.other.pid, age=3600.0)     # the number was reused after a crash
        guard = _guard(self.path, self.lines.append)
        with guard:
            self.assertEqual(open(self.path).read(), str(os.getpid()))
        self.assertFalse(os.path.exists(self.path))
        self.assertIn("started after the lock was written", " ".join(self.lines))

    def test_a_lock_of_a_process_that_is_gone_is_stale(self):
        self.other.kill()
        self.other.wait()
        self._write(self.other.pid)
        with _guard(self.path, self.lines.append):
            pass
        self.assertFalse(os.path.exists(self.path))

    def test_an_unknown_start_time_keeps_the_lock(self):
        self._write(self.other.pid, age=3600.0)
        original, gpu_guard._pid_started = gpu_guard._pid_started, lambda pid: None
        try:
            with self.assertRaises(gpu_guard.GpuBusy):
                _guard(self.path, self.lines.append).__enter__()
        finally:
            gpu_guard._pid_started = original

    def test_the_start_time_of_this_process_is_about_now(self):
        started = gpu_guard._pid_started(os.getpid())
        if started is None:
            self.skipTest("the start time of a process cannot be read on this platform")
        self.assertLess(abs(time.time() - started), 3600.0)
        self.assertLessEqual(started, time.time() + 2.0)


class Pacing(unittest.TestCase):
    def test_a_wall_clock_set_back_does_not_end_the_job(self):
        guard = gpu_guard.GpuGuard(duty=0.25, lock=False, log=lambda line: None)
        guard._check = lambda: None
        real, wall = time.time, [time.time()]
        gpu_guard.time.time = lambda: wall[0]
        try:
            with guard:
                time.sleep(0.02)
                wall[0] -= 1.3                      # a time-server correction inside a block
                guard.tick()
        finally:
            gpu_guard.time.time = real
        self.assertGreater(guard.idle_s, 0.03)      # rested three times the block


if __name__ == "__main__":
    unittest.main()
