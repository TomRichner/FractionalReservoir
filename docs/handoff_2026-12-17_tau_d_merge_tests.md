# Handoff: tests to run on the work PC after the `tau-d-per-neuron` merge

- **Date:** 2026-12-17
- **From:** the Mac mini, where the merge was made
- **For:** Tom, or an agent, on the work PC
- **Status:** **open.** These tests have NOT been run on the merged code.

## What was merged

`tau-d-per-neuron` is in `main`: an optional dendritic time constant per
neuron in `SRNNCellTypePairs` (`tau_d_spread`, `tau_d_values`,
`tau_d_seed`). **It is off by default and no paper preset turns it on**,
so the paper's networks should be unchanged. Design and limits:
`docs/notes/Per_neuron_tau_d_design.md`.

`main` as it was before the merge is tagged **`pre-tau-d-merge`**
(`b6b46f5`).

## Why these tests could not be done on the Mac mini

1. The byte-exact references were saved on the work PC. On the Mac the
   same tests fail with or without this branch, at rounding level
   (median relative difference about 1e-15), so a failure there says
   nothing about the merge.
2. The stages tier is byte-exact too and needs a parallel pool. The Mac
   has 16 GB of memory and runs without one.
3. The paper run is sized for 12 workers.

## Get the code

```bash
git fetch --tags origin
git checkout main
git pull --ff-only
git log --oneline -3     # the merge and this note should be at the top
```

## Run these, in this order

In MATLAB, from the repository, on a clean tree:

```matlab
setup_paths(); pool_set(12);      % the stages tier needs a pool, of any size

% 1. Byte-exact, about a minute each. The most important ones.
run_all_tests({'test_regression_rapid', 'test_regression_rapid_chain', 'test_regression_rapid_release'});

% 2. Byte-exact, about 3 minutes.
run_all_tests('test_regression_stages');

% 3. Release noise. Fails on the Mac with or without the branch.
run_all_tests('test_release_noise_model');

% 4. The quick suite. Includes 1 and 3 and the tolerance tiers.
run_all_tests('quick');

% 5. The paper's pipeline at its smallest size, analyses then figures.
mu7chain_run('essential');
```

Step 5 writes `data/mu7chain_essential` and `figs/mu7chain_essential_*`,
overwriting an earlier `essential` run there. Move that run aside first
if you want to keep it.

**Expected:** 1 to 4 all pass, and 5 finishes with no error. The full
tier (`test_regression_bundle`) is not asked for: its reference was
already stale before this merge.

## If something fails

Run the same test on the code before the merge:

```bash
git checkout pre-tau-d-merge
```

- **It fails there too:** the merge did not cause it.
- **It passes there:** the merge did. Do not replace a reference or
  loosen a tolerance. To take the feature out of `main`, find the merge
  with `git log --merges --oneline -3` and run
  `git revert -m 1 <that commit>`.

Return with `git checkout main`.

## Two things to know

- **Do not pool sweeps from before and after the merge.** The three new
  properties appear in `ParamSpaceAnalysis2.resolved_defaults`, and
  `same_config` compares that list, so it is expected to refuse the
  pair (read from the code, not tested). Finished runs can still be
  redrawn on their own.
- **Do not turn the spread on in a paper stage yet.** About 60 files
  under `src/analysis/` and `src/figures/` read `tau_d` and most have no
  guard. One that reads `model.tau_d` would silently use the nominal
  value.

## What was checked on the Mac mini

All finished on the merged code:

- With the spread off, every saved value of three regression runs
  (3,950) is identical to the code's before the merge.
- The paper's multiple-timescale network has no spread and one `tau_d`
  of 0.1 s.
- The three `tau_d` test files pass.
- Quick suite: 108 of 112 pass. The other four also failed on this Mac
  before the merge: `test_regression_rapid`, `_rapid_chain` and
  `_rapid_release`, with the same number of differing rows as before
  (283, 429, 422), and `test_release_noise_model`. **On the work PC these
  four are expected to pass.**

Details: the entry of 2026-12-17 in `docs/WORKLOG.md`.

## When done

Add an entry to `docs/WORKLOG.md` with what each step showed, and change
the status at the top of this note.
