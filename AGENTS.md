# Guidance for AI contributors

Chromatin Studio is a local research prototype for coupled chromatin mechanics, protein reactions and transcription. Continue from the implemented system; do not assume that a requested scientific capability has already been calibrated or validated.

## Read first

1. [Current project status](docs/PROJECT_STATUS.md): completed work, evidence, limitations and next milestones.
2. [Development guide](docs/DEVELOPMENT.md): architecture, commands and how to maintain this handoff.
3. [Implementation contract](CONTRACT.md): configuration, API and reaction semantics.
4. The relevant section of [README.md](README.md), then the implementation and tests for the requested change.

Use the current user request to determine scope. The roadmap describes unfinished work; it is not an instruction to launch long simulations, submit cluster jobs, publish data or redesign unrelated components.

These files can also be supplied explicitly to an AI that does not automatically read `AGENTS.md`. No particular AI service or prior chat history is required.

## Scientific distinctions to preserve

- The supplied presets have **no accepted empirical physical clock**. Calibration tools, processed reference data and synthetic tests exist; the production length/time fit has not been completed. A polymer clock converts units but does not independently fit protein or transcription kinetics.
- Protein association inputs are conditional encounter hazards and affinity multipliers. Do not relabel them as measured molar `kon` or `Kd`. The diffusion-limited estimator is a separate idealized calculation.
- The app's OpenMM/polychrom backend integrates motion while the host CPU evaluates forces and reactions. The separate OpenMM coupled engine (`openmm_coupled.py`) evaluates every force on the device and runs reactions on the host, and has been checked on OpenMM's CPU platforms and on the two GPUs of one PC (RTX 2060, 2026-12-25/26: forces, one restart test, and replica statistics consistent with NumPy for pool exchange, a short transcription run and rare binding, all preliminary; RTX 3090, 2026-12-27: cluster formation and dissolution at reaction intervals 1 and 4 consistent in a run that meets the sampling standard; loops untested), where it was no faster than the compiled CPU engine for ~2,000 particles. CUDA support is not evidence of full-model GPU acceleration or completed GPU validation.
- The fast engines (`compiled.py`, `openmm_coupled.py`) draw their own motion noise, so their runs are statistically equivalent to the NumPy engine at a reaction interval of 1, not the same trajectory. For verification the compiled engine can be given the model's generator (`reference_stream=True`); it then reproduces the NumPy engine step for step (`tools/fast_engine/shadow.py`). That check exists for the compiled engine at a reaction interval of 1 only. A larger reaction interval is a numerical parameter, and the OpenMM engine can only be compared statistically: do not report results from either without the comparison for that model and process, and say which processes a comparison actually exercised ([docs/FAST_ENGINES.md](docs/FAST_ENGINES.md)).
- Current bounds are 4,000 chromatin beads and 6,000 chromatin/protein particles; individual RNA has a separate 5,000-record limit. A 20 Mb model at 200 bp per bead needs 100,000 chromatin beads and is unsupported.
- Nucleosomes are occupied/vacant genomic sites, with coarse turnover and sliding. IDRs are domain-and-sticker chains. Speckles and nucleoli are imposed spatial fields. Do not imply wrapped DNA, residue-level proteins, self-assembled organelles or validated liquid–liquid phase separation.
- Promoter paths and initiation are stochastic within frozen-rate reaction intervals; mechanics and reaction families are operator split. Do not call the complete coupled simulation an exact global Gillespie process.
- Save-run exports and cluster bundles are not exact stochastic restart checkpoints. Exact restart is a separate file written by `chromatin_studio.checkpoint` (bit-identical for the NumPy and compiled engines on the same machine and libraries; on CUDA identical in one test only). Sampling summaries and event buffers are bounded; they are not complete trajectories.
- Numerical checks, an analytical reference-model comparison, a published-figure reproduction and empirical biological validation are different levels of evidence.

## Working rules

- Preserve the user's active model and trajectory. Use isolated simulations or a separate local instance for tests and recording. Inspect current processes before starting or stopping a server; a port mentioned in a handoff is not proof that a server is running.
- Keep draft edits separate from the applied run. Apply/restart is an explicit state change. Studies and cluster export operate on independent configurations.
- Keep snapshots, rate diagnostics and UI summaries read-only; they must not draw from the model RNG or mutate physics. Demonstrate events from real engine transitions.
- Preserve optional defaults and backwards compatibility unless the user requests a behavior change. Explain changes that invalidate seed replay or physical calibration.
- Test one mechanism at a time before interpreting a combined model: see [component studies](docs/COMPONENT_STUDIES.md). Each study is one self-contained file; change or add a study without editing the others. Keep its three evidence labels apart, and say whether an experimental comparison is input-matched, tuned or a prediction.
- Run checks that match the change. Record skipped platforms, the actual backend and the scope of any scientific claim. Never turn missing GPU hardware into a passing GPU result.
- Use existing tutorial sources and capture real UI states. Preserve natural narration at 1×; do not speed speech to fit old timings. See [tutorial instructions](tutorial/README.md).
- The user authorized public release of the tool, hypothesis examples, tutorial and development handoff on 2026-11-06, excluding the complete manuscript. Keep the full manuscript, full-text extractions, credentials and machine-specific local notes out of the repository. Included simulated examples/reference summaries are intentional public tool content. Do not treat this as permission to publish future experimental data automatically.
- Run data (trajectories, calibration reports, run scripts), documents and the lab notebook live outside the repository. Every such location comes from the gitignored `local_paths.yaml` at the repository root (template: `local_paths.example.yaml`), read through `chromatin_studio/local_paths.py`; never hard-code a machine path in code, scripts or docs, and refer to folders by key (`results_dir`, `runs_dir`, ...). Run `python tools/paths.py --check` before reading or writing run data; if the file is missing, ask the user. `LOCAL_DATA.md` (gitignored) describes what is in the run folders. Never commit run data, `local_paths.yaml` or `LOCAL_DATA.md`.
- Task ownership is temporary. Coordinate concurrent edits, but do not infer permanent ownership from names in an earlier chat.

## Owner's standing preferences (added 2026-11-27)
- **Short status page.** `STATUS.md` is the one-page view of where the project stands and what is next. [docs/PROJECT_STATUS.md](docs/PROJECT_STATUS.md) stays the detailed record; keep the two consistent.
  Rewrite it at the end of a session (under 40 lines; replace, do not append).
- **Parked thoughts.** When the owner mentions an idea that is not for now ("park this", "note for later", an aside outside the
  current task), add it to `THOUGHTS.md` in their words with a concrete **Revisit when** condition, and say in one line which
  condition you recorded. Do not act on it. List the entries with `python tools/thoughts.py` at the start of a session and at wrap-up;
  when the current work meets an entry's condition, raise it in a sentence or two and let the owner decide, then record it as
  adopted or dropped. Never delete an entry.
- **Do the obvious next thing, at most two.** When the next step is clear, do it instead of asking: it follows directly from the
  task or is tagged `[auto]` in `STATUS.md` (`python tools/next_steps.py --auto`), git can undo it, it needs no long GPU run, money or
  new dependency, and it does not change the scientific direction or what a result means. After the task the owner asked for, do
  at most TWO such follow-ups per session and write every other one into `STATUS.md` under Next as `- [auto] ...`; they are
  picked up next session, or all at once when the owner says "go ahead with the next steps". Ask first for anything tagged
  `[ask]`, a choice between scientific alternatives, deleting data, publishing, or changing a tolerance or expected value so a
  check passes. Note self-started work in `STATUS.md` under Last session with `(auto)`. Everything under "Scientific distinctions to preserve" and "Working rules" above still binds: the roadmap is not permission to launch long simulations.
- **Research-grade simulations (added 2026-12-25).** The owner wants every simulation research grade and distrusts runs that finish fast. Every simulation result carries a sampling label under [docs/RESEARCH_GRADE.md](docs/RESEARCH_GRADE.md), computed by `chromatin_studio/sampling.py`: research grade, preliminary or pipeline test. Size a run that is meant to produce a result from the **measured** relaxation time (burn-in 5 and production 10 relaxation times, 8 independent replicas with two kinds of starting state, one case at half the time step and one at double size). Write **preliminary** next to the number of any shorter run wherever it appears (paper, status pages, messages to the owner); do not present it as a result, fit to it or build on it. Never change a threshold of the standard, a tolerance or a recorded fact to make a label pass; after a rerun, update the facts in `docs/paper/data/research-grade-audit.json` and run `python docs/paper/analysis/research_grade.py`. The label says how well the model was sampled, not that the model is right. A long run still needs the owner's go-ahead as stated above.
- **Git.** The owner wants git updates to just happen: after a completed unit of work with the matching checks passing, commit with a clear message and push to `main` without asking for confirmation. Never force-push or rewrite history. Publishing releases, data or manuscript material still needs the owner's explicit approval, as stated above. In force until the owner says otherwise.

## At the end of substantive work

Update [PROJECT_STATUS.md](docs/PROJECT_STATUS.md) with the date, completed behavior, evidence, remaining work and the next concrete step. Update the contract when interfaces or semantics change. Keep old reports attributable to the source that produced them; do not alter an old result to make it look current.

Also update `status.json` at the repository root. It feeds the public status page at https://chb-bohrer.github.io/chromatin-studio/ and the Fun Code page on the lab site. Keep its node states (built, partial, planned), notes and `as_of` date consistent with PROJECT_STATUS.md, and keep it public-safe: no unpublished results, credentials or manuscript text.

Keep the software paper current: when you change code, update the section(s) of `docs/paper/sections/` whose header comment names the changed file, rerun only the validation check for a mechanism whose numbers could change, and rebuild with `python docs/paper/build.py` (it redraws only stale figures and never runs a simulation). Commit the section, data, figures and PDF with the code. See [docs/paper/README.md](docs/paper/README.md).

For documentation-only changes, check links and factual consistency. Do not rerun expensive scientific workloads merely to refresh a date. Report what actually ran in the current session.
