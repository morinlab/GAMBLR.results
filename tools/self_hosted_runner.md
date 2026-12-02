# Data tests on a self-hosted GitHub Actions runner

The tests in `tests/testthat/test-data-*.R` read GAMBL results, so they only run
where that data is reachable. Elsewhere, including GitHub-hosted runners, they
are skipped. `.github/workflows/data_tests.yaml` runs them on a self-hosted
runner on the GSC network, so they show up as a check on pull requests.

## Running the tests by hand

On the GSC server, from a GAMBLR.results checkout:

```sh
Rscript tools/run_data_tests.R                        # everything
TEST_FILTER=data-ssm Rscript tools/run_data_tests.R   # one file
GAMBLR_SLOW_TESTS=true Rscript tools/run_data_tests.R # also the slow tests
```

Slow tests are skipped unless `GAMBLR_SLOW_TESTS=true`. At the moment these
are the gene expression tests (`test-data-expression.R`): every
`get_gene_expression()` call greps the whole tidy expression file, which can
take many minutes. Pull request checks skip them; to run them on the runner,
start the workflow by hand (**Actions > GAMBLR.results data tests > Run
workflow**) and tick "Also run slow tests". Run them before a release or
when changing expression code.

From R: `devtools::test()` (on the GSC network), or
`Sys.setenv(GAMBLR_DATA_TESTS = "true"); devtools::test()` elsewhere with an
ssh session set up. testthat runs each test file from `tests/testthat`, so
every data test starts with `local_gambl_test()`, which moves it to
`GAMBLR_TEST_WD`: the directory holding your config.yml. The script sets
this to the directory you launch it from; with `devtools::test()`, set it
yourself (`Sys.setenv(GAMBLR_TEST_WD = getwd())`), or it defaults to the
package root.

## Snapshots

Some tests compare per-sample counts for the pinned samples
(`tests/testthat/fixtures/pinned_samples.txt`) against
`tests/testthat/_snaps/`. The first run on the server creates them; commit
them. When a snapshot test fails, run the tests on the server, then
`testthat::snapshot_review()` to see the difference. If the change is
expected (code change, or a pinned sample was reprocessed), accept it and
commit the updated `_snaps/` files. On the runner, failed snapshots are
uploaded with the run's artifacts as `*.new.md`.

The workflow does not create snapshots: on CI, testthat fails a snapshot test
that has no snapshot yet, so generate them on the server first.

## Setting up the runner (once)

The runner makes outbound HTTPS connections to GitHub only; GitHub never
connects into the GSC network. Check with GSC IT that a long-running process
doing this is allowed.

1. In GitHub: **Settings > Actions > Runners > New self-hosted runner**
   (repository, or the morinlab organization to share it across GAMBLR
   repositories). Follow the Linux download and `./config.sh` steps on a
   server that can read GAMBL results, as a user with read access to them.
   When asked for labels, add `gambl`. The workflow runs only on runners
   labelled `self-hosted` and `gambl`.
2. Give the runner its R environment. In the runner directory, `.env` sets
   environment variables for every job, e.g.:

   ```
   PATH=/path/to/R/bin:/usr/local/bin:/usr/bin:/bin
   GAMBLR_RENV_PROJECT=/path/to/GAMBLR-dev
   GAMBLR_TEST_WD=/path/to/directory/with/config.yml
   ```

   `GAMBLR_TEST_WD` is required on the runner: each job starts in a fresh
   checkout, which has no config.yml of its own.

   `GAMBLR_RENV_PROJECT` is optional: if set, `tools/run_data_tests.R` loads
   that renv project so the tests use its GAMBLR.data, GAMBLR.helpers,
   GAMBLR.utils and GAMBLR.viz. Otherwise R's default library must have them,
   plus devtools and testthat. GAMBLR.results itself is always loaded from the
   checkout being tested.
3. Run it as a service so it survives logouts and reboots:
   `sudo ./svc.sh install <user> && sudo ./svc.sh start`. Without root,
   run `./run.sh` in `screen`/`tmux`, or from a `@reboot` cron entry.
4. **Settings > Actions > General > Fork pull request workflows from outside
   collaborators:** choose "Require approval for all outside collaborators".
   The workflow also refuses to run pull requests from forks.
5. Optionally make "GAMBLR.results data tests / data-tests" a required status
   check in the branch protection rule for `main`.

## Security notes

The repository is public. A self-hosted runner runs whatever the workflow
checks out, as the runner's user, with that user's access to patient data.
So:

- Never remove the `if:` condition in `data_tests.yaml` that skips pull
  requests from forks, and never use `pull_request_target` for this workflow.
- Run the runner as a user with read-only access to GAMBL results, not as a
  user who can write to them.
- Keep test output free of patient-level data beyond sample IDs: the snapshots
  and the uploaded artifacts hold per-sample counts only.
