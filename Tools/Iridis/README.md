<!-- [Claude-authored] -->
# PN sweeps on Iridis

Slurm job arrays for the 5PN runs that are too heavy for the laptop: one task (one Mathematica kernel, one core)
per mode.

| task file | what | tasks | per task |
|---|---|---|---|
| `tasks_n20.txt` | s = -1 (and s = +1 by Teukolsky-Starobinsky): (4,3), (4,4), (6,1)-(6,5), (7,1)-(7,6); s = 0 (chi and h^L): (4,2), (4,4), (6,2), (6,4), (7,1), (7,3), (7,5); 5PN, n = 20 | 20 | 8 GB, 8 h |
| `tasks_n24.txt` | s = -2 (and s = +2): 2 <= l <= 7 except (2,1); 5PN plus 3 extra orders, n = 24 | 26 | 16 GB, 48 h |
| `tasks_kappa.txt` | kappa_ll at 5PN (P = 10) for (1,1), (2,2), `Prototypes/KappaPN_run.wls` | 2 | 4 GB, 12 h |
| `tasks_fill.txt` | the field files of every other l <= 7 mode (s = -1, 0 at 5PN, s = -2 (2,1) at 5PN + 3), from the radial series already cached, so that `Results/LorenzPN/5PN` and `5PN_extra3` are complete for `MetricModePNFromFiles`; chi and h^L of l + m odd are written as zero without computing | 37 | 8 GB, 4 h |
| `tasks_h5PN.txt` | prepared, not submitted: the inputs for complete 5PN h_ab (s = -2 with 5 extra orders, n = 28; s = -1 and s = 0 with 2, n = 24; all l <= 7). `submit.sh h5pn`, on its own, after checking `$MetricModePNExtraOrders` | 83 | 32 GB, 72 h |
| `tasks_test.txt` | s = -1, (2,2) at 1PN: a one-minute check of the setup | 1 | 4 GB, 30 min |

The modes left out are already in `Results/LorenzPN/RadialSeriesCache` (see `Results/LorenzPN/README.md`). Every
task also compares its fields with the numerical Lorenz modes at `a = 1/2`, `r0 = 100, 1000, 10^4` (the error
must fall by at least the first neglected half order per decade), printed in its log.

Outputs, under `$WORK = /scratch/$USER/lorenzpn`:

- `cache/R_s<s>_l<l>_m<m>_n<n>.wxf`: the radial series (seeded with the ones in the repository)
- `out/5PN/<Type>_s<s>_l<l>_m<m>.m` (s = -1, 0, 1) and `out/5PN_extra3/...` (s = -2, 2), in the format of
  `Tools/ExportLorenzPN.wls` plus the key `"ExtraOrders"`. For s > 0 only the field is computed (`"Amplitudes"`
  is `Missing["NotComputed"]`): the s > 0 amplitudes need their own radial series and would double the cost. Set
  `AMP_POSITIVE=1` before `submit.sh` to get them anyway.
- `out/kappa/kappa_<l><m>_sym_P10.m`
- `logs/pn_<array>_<index>_<jobid>.out` and `status/<tag>.done` / `.failed`

## Before the first run

**Mathematica licences.** Each running task holds one kernel licence for its whole run (hours for n = 24). The
user's limit on Iridis is 64 kernels at once; the arrays run at most 20 + 26 + 2 + 16 = 64 (`MAXRUN_N20`,
`MAXRUN_N24`, `MAXRUN_KAPPA`, `MAXRUN_FILL` in `config.sh`). Lower them if other Mathematica jobs
share the licence: jobs that cannot get a licence fail at start-up with a licence error in the log.

**Module name.** `config.sh` loads `module load mathematica` and then looks for `wolfram`, `math`,
`WolframKernel` or `wolframscript`. If `module avail 2>&1 | grep -i -E 'math|wolfram'` shows another name, run
with `MATH_MODULE=<name>` (or `WOLFRAM_CMD="/path/to/wolfram -script"`).

## Commands

On the laptop, copy the two paclets the package needs (the same versions as the laptop's):

```bash
ssh iridis6.soton.ac.uk mkdir -p paclets
rsync -a ~/Library/Wolfram/Paclets/Repository/KerrGeodesics-0.9.0 ~/Library/Wolfram/Paclets/Repository/SpinWeightedSpheroidalHarmonics-1.0.1 iridis6.soton.ac.uk:paclets/
```

On Iridis (login node):

```bash
git clone -b lorenz-pn git@github.com:Kevin-Cunningham/TeukolskyLorenzPN.git ~/TeukolskyLorenzPN
cd ~/TeukolskyLorenzPN
Tools/Iridis/setup.sh
Tools/Iridis/submit.sh test
```

(The SSH clone needs a key on Iridis that GitHub knows; otherwise use the https URL with a personal access token.
Later: `git pull` in `~/TeukolskyLorenzPN`.)

`setup.sh` makes the scratch directories, seeds the cache and prints the Mathematica version found. When the
test job has finished, `Tools/Iridis/status.sh` should show `tasks_test: 1/1 done`, and its log
(`/scratch/$USER/lorenzpn/logs/pn_test_1_*.out`) should end with `exit code 0`. Then:

```bash
Tools/Iridis/submit.sh all
Tools/Iridis/status.sh
```

`submit.sh n20`, `n24`, `kappa` or `fill` submits one array. Resubmitting skips finished tasks (those with a `.done`
marker), so after a timeout or a licence failure just run the same `submit.sh` again; to give the n = 24 tasks
more memory, edit `16G` in `submit.sh`. After `git pull` of a change to `Kernel/PN.wl`, delete
`$WORK/cache` (the series depend on it).

Back on the laptop, from the clone:

```bash
Tools/Iridis/collect.sh
```

It copies the new radial series into `Results/LorenzPN/RadialSeriesCache`, the field files into
`Results/LorenzPN/5PN` and `5PN_extra3`, the kappa modes into `Prototypes/KappaPN_results`, and the logs into
`Tools/Iridis/logs` (not tracked). With the radial series in the local cache
(`cp -n Results/LorenzPN/RadialSeriesCache/*.wxf ~/Library/Wolfram/ApplicationData/Teukolsky/LorenzPN/`),
`Tools/ExportLorenzPN.wls` can then produce any 5PN file locally in minutes, e.g. the plain 5PN s = ±2 files or
the s > 0 amplitudes.

## Files

| file | role |
|---|---|
| `config.sh` | paths, module, partition, throttles; every setting can be overridden from the environment |
| `submit.sh` | `sbatch` of one array per task file, with its memory and time |
| `array.sbatch` | one array task: reads its line of the task file, runs the kernel, writes the status marker |
| `run_task.wls` | the Wolfram side: `LorenzAmplitudesPN` / `LorenzFieldPN` with `{eta, "5PN"}` and `"ExtraOrders"`, or `KappaPN_run.wls` |
| `setup.sh`, `status.sh` | one-time setup and progress on Iridis |
| `collect.sh` | results back into the repository (run on the laptop) |
