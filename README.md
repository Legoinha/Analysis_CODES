# ppRef multiplicity analysis

The `ppref` branch is for pp reference data. The `main` branch remains the primary PbPb development line. Both use the same ROOT macros and directory layout.

## Switch branches

In an existing checkout, finish or stash local edits first. Let any jobs that read this checkout finish before switching branches.

```bash
git fetch origin
git switch ppref
git pull --ff-only
```

Return with `git switch main`. For simultaneous work, use a separate worktree instead of switching an active checkout.

## Run the nominal analysis

Use Python 3, ROOT, PyROOT, RooFit and RooStats from the same installation (tested with ROOT 6.32 in LCG_106). From the repository root, first check the scored inputs. Run the full calculation on a batch worker with access to all input files.

```bash
python3 resultER/run_ppref.py samples.json --check
python3 resultER/run_ppref.py samples.json
```

For the full sample followed by both track categories, use a separate run name.

```bash
python3 resultER/run_ppref.py samples.json --split --name local-tracks
```

The driver creates `../ppref-results/nominal/` beside the checkout. Use `--parent DIR` to write under `DIR/ppref-results/`. An existing run directory is never reused. Each run contains a copy of the input manifest, event weights, logs and a directory per category. Look for `all/ratios.pdf`, `all/ratios.csv` and `all/ratios.root`. The optional `zero/` and `positive/` directories use the same format.

Use this driver for isolated pp outputs. Older standalone macros and historical scripts under `logs/` retain their original working directories and paths. Do not run them against the same output area as an active analysis.

### Scored inputs

Supply a trusted local JSON manifest using the `ppc-ml-v1` format. The [reader](fitER/ppref_ml.py) expects `train_tag`, `recipe`, `score` (`Prediction`), a ROOT expression in `pre_cut`, `pt_range`, and contiguous `bins` with `low`, `high` and `working_point`. Each entry in `samples` has a `source`, an absolute `path` to a full scored ROOT file and a `tree`.

| Sample keys | Candidate tree | Other trees |
|---|---|---|
| `data` | `ntmix` | `ntEvent` |
| `x`, `x_np` | `ntmix_X3872` | `ntEvent`, `ntGen` |
| `psi`, `psi_np` | `ntmix_PSI2S` | `ntEvent`, `ntGen` |

The score must exceed the working point in its pT bin. The reference setup covers 10–50 GeV with internal edges at 15 and 20 GeV. The multiplicity bins use 0, 20, 30, 50 and 100 charged tracks.

## Analysis layout

| Directory | Responsibility |
|---|---|
| `flatER` | Flat trees and event weights before candidate selection |
| `selectionER` | Training, scoring and working points. The driver starts from scored files. |
| `fitER` | MC signal shapes and DATA mass fits with and without the displacement cut |
| `plotER` | Signal sWeights, prompt leakage and nonprompt displacement efficiency |
| `effER` | Acceptance times efficiency maps, MC closure and corrected yields |
| `resultER` | Branching-fraction-weighted X(3872) to ψ(2S) cross-section ratios by production source |

The split uses `Bdr5_mult == 0` and `Bdr5_mult > 0` on DATA candidates only. Both categories use the unpartitioned MC. This assumes the corrections apply across the two local track environments. The displacement requirement is `BLxy * Bmass / Bpt > 0.015` cm. Reported errors are statistical and omit the covariance of nested DATA fits. Review fit quality, closure and systematic variations separately.

A failed fit stops the run. Inspect the category log before changing any model or binning. Completed categories remain available.

## Collaboration

- Start a short topic branch from an up-to-date `ppref`. Open a small pull request targeting **ppref** and request review from the other analyst.
- Keep the existing functional directories and command-line conventions. Use English for code, documentation and reviews. Keep local paths, manifests, data, logs and plots out of Git.
- Check the original PbPb invocation when editing shared code. Include the pp command and a numerical comparison in the review.
- Propose shared improvements separately from a topic branch based on **main**. Bring over only the relevant changes. Agree on the scope and obtain review before merging. Never push directly to main or force-push a shared branch.
- Review updates from main in a separate pull request into ppref. Keep pp-specific settings and outputs on ppref.
