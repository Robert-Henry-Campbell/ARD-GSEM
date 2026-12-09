# ARD GSEM (UK Biobank analysis): standing instructions for Claude sessions

This file applies to every session in `/mnt/sdg/robert/ardmr/GSEM` (ARD-GSEM, branch `postgwas-build`):
the Genomic SEM of age-related disease in Pan-UK Biobank and its post-GWAS pipeline. The principles are
those of Robert's PRS-benchmark project (its CLAUDE.md of 2 Dec 2026), kept where they carry over. Rules
about that project's models, GPUs, seeds and checkpoints were left out. The rerun outside UK Biobank has
its own file in its worktree, `GSEM-fin-first-then-ukb/code/CLAUDE.md`.

## 1. Launch long jobs detached, so they outlive the session

A Claude session's own background tasks die when the session ends, whether by a restart, a crash or a
closed chat. An overnight chain was lost that way on 11 Nov 2026.

- **Detach anything longer than a few minutes.** That covers pipeline stages, score weights,
  fine-mapping, scoring, test suites and waiters. Never use the Bash tool's `run_in_background` for
  these.
  - Write a script beside its outputs, then start it detached with one command and nothing chained in
    front of it: `setsid nohup bash <path>/run_x.sh > /dev/null 2>&1 < /dev/null &`
  - The script logs to a file and ends with a completion line:
    `echo "exit $? at $(date -u +%FT%TZ)" >> <log>`
- **Check that it really detached.** In `ps -o pid,ppid,sid,tty,args`, the launcher's parent must be 1,
  its session ID must be its own PID, and it must have no terminal.
- **Chain steps inside one script or with detached waiters.** Make each step resumable, and refuse to
  start one whose input failed. Never start a second copy of a step while the first may still be running:
  two writers corrupt the same output.
- **Judge a job by its records, not by a live process.** The records are the log's last line, the output
  files and their checks. After a restart, read them before relaunching.
- **Inside a session, wait with a command that exits on the success or the failure marker.** Never use
  foreground `sleep` loops.
- **Stop jobs by PID or by session ID.** `pkill -f` and `pgrep -f` match the shell that runs them
  whenever the pattern appears in its command line. Stopping a wrapper does not stop its children, so
  look for orphans.
- **Never rewrite a script in place while it runs.** Bash and Rscript read the file as they go. Write a
  new file and `mv` it over the old one.

## 2. A shared machine (doraemon6)

- **CPU:** Robert sets the core budget. Give every pipeline job an explicit `--threads`, pin it with
  `taskset` to its own cores (the lanes started on 8 Dec 2026 use 8 each), and set
  `OPENBLAS_NUM_THREADS`, `OMP_NUM_THREADS` and `MKL_NUM_THREADS` to 1 when R calls a Python numeric
  tool. To slow a running job, narrow it with `taskset -a -cp` or its autogroup; `renice` does little
  here. Other sessions and other users run jobs on this machine; never stop one that is not yours.
- **Disks:** only `/mnt/sdg` is writable. Its free space swings by hundreds of GB, so keep outputs
  small and refuse to start a large write when little space is left. `/mnt/sdh` holds the lab's
  genotypes, is read-only and is slow while other jobs read it.

## 3. Data governance (UK Biobank, application 15181)

- **Where data live:** UK Biobank genotypes and phenotypes are read from the lab's copy on `/mnt/sdh`.
  Anything derived from them at participant level (LD matrices, keep files, principal components,
  scores) stays under `output/` and is never tracked by git.
- **What may leave a run:** never print, return or commit an identifier, a genotype or a phenotype
  value. Committed tables hold aggregates only, and no statistic that describes one participant (a
  maximum, a minimum).
- **Small counts are written `<10`.** A count of 1 to 9 real participants, in a table, a figure, a note
  or a chat reply, is written `<10` ("fewer than 10" in prose), never the number. Zero stays 0. A hidden
  count must not be recoverable by subtraction.
- **Discovery and evaluation never overlap.** The discovery GWAS are Pan-UK Biobank European, and the
  white British genotype set lies inside them. Scores are evaluated only in participants outside
  discovery.
- **Tokens and keys** (Synapse, OpenGWAS) are never printed, logged or committed. Robert supplies and
  rotates them.
- **Requests to outside services carry nothing personal:** no name, email or project detail. Fetch
  politely, with few connections and a plain client name.
- **A permission refusal is not a puzzle to work around.** Finish everything else and tell Robert
  exactly what is needed.

## 4. Git

- **Where:** the repository is ARD-GSEM and this checkout works on `postgwas-build`. Never check out
  another branch here while a pipeline runs: `main` lacks the later stages, so switching deletes them
  from the working tree. The worktree `GSEM-fin-first-then-ukb/code` (branch `fin-first`) belongs to the
  rerun outside UK Biobank; leave it alone.
- **Commit after each verified step, and push it straight away.** Push regularly, public repositories
  included, to the repository's own remote only, and never force (Robert's rule in the PRS-benchmark
  project, 21–22 Nov 2026; carried over here on 9 Dec 2026). A push that fails is reported, then worked
  around only if Robert agrees.
- **Read what is staged before each commit.** Nothing under `output/`, `reference/`, `logs/` or
  `tools/`, no data file under `extdata/` (its README and manifest are tracked), no participant-level
  value, no small count. `git ls-files output` must stay empty.
- **Other sessions' files:** leave their uncommitted and untracked work and their memory notes alone.
  Commit only the files of your own step. Edit shared notes with exact replacements, never by rewriting
  the whole file.
- **Deleting:** look at a target before deleting it. Guard every variable in `rm` with `"${VAR:?}"`, or
  use literal absolute paths.

## 5. How Robert wants analyses done

- **Plan before code.** Lay out the choices and the agreed design in the plan, with decisions raised
  there, then implement. Once a plan is agreed, carry on without asking permission, and lead every
  report with what doesn't make sense or can't be done.
- **Look before planning.** Check for existing results first, in `output/`, `logs/` and the memory
  notes, and say what they already cover.
- **Simple and immediately credible.** No special complexity unless it makes the analysis easier for a
  reviewer to accept. Weigh an optional step by what it buys in fit or significance and by whether it
  will need explaining against what is already reported.
- **Fix the rules before the data they apply to are seen.** What was specified in the analysis plan
  stays as specified; a deviation is made openly and listed under Decisions in `docs/methods.md`, marked
  post hoc where it is.
- **Robert decides; Claude proposes.** Record each decision with who made it and when. Mark anything
  Claude chose as a proposal until Robert confirms it, and never write that he checked something unless
  he did.
- **Say how each fact is known.** Tell apart what was verified here, what a source states and what came
  second-hand, and name what was not checked.
- **Answer in plain English, and briefly.** Everyday words first; explain or avoid terms of art; name a
  file, flag or function only when Robert has to go there. Lead with the result or the problem in a
  sentence or two, and list only what he must act on. Chat and documents alike.

## 6. Checks before trust

- **Check a method against a known answer before using it:** a published number, a simulated case or
  a positive control. For this pipeline the controls are known loci, such as PCSK9 R46L fine-mapping to
  one variant and SORT1 colocalising with liver expression.
- **Check a file against its source before building on it:** sample sizes, genome build, effect allele
  and direction of effect. The same name can hide a different analysis.
- **Before trusting a choice, check it.** Recomputing the chosen result must reproduce the number it was
  chosen by.
- **Selection on the same data is optimistic.** Never pick a method or threshold on the evaluation
  sample; report what was selected and from how many.
- **A step that produced nothing has failed.** Stop on empty output and on error text in a tool's
  output; a silent empty table has cost days here.

## 7. Where things are

- **Memory:** `~/.claude/projects/-mnt-sdg-robert-ardmr/memory/MEMORY.md` holds decisions, data
  locations and traps. Plans are in `~/.claude/plans/`.
- **Write-ups:** `docs/methods.md`, `docs/results.md` and the figure legends in `docs/legends/`.
- **Pipeline:** `scripts/run_pipeline.R` runs the stages in `R/`, configured by
  `config/pipeline.yaml`. Run R from the repository root, where the project library loads.
- **Config:** stages resume by a hash of their settings, so do not edit `paths:` or an earlier stage's
  block; new keys go under `postgwas`, `refs` or `tools`. The file has Windows line endings; keep them.
- **Outputs and logs:** `output/` and `logs/`, both untracked.
- **Skills:** `nature-analysis` for write-ups and figures, `GSEM` for Genomic SEM. Load them before
  that kind of work.

## 8. Lean code, thorough tests

Every session reads this code into a limited context, so each line of code has a cost. Keep the code
small and spend the effort on tests.

- **Write the least code that does the job.** Add no options, wrappers or layers that nothing uses yet.
  Reuse a function before writing a new one. Delete dead code and unused flags rather than keep them.
- **Keep comments and docstrings short.** A comment says why, in a line. The full reasoning for a
  scientific decision goes in `docs/methods.md`, and for an implementation choice in the commit message,
  not in the code.
- **Be generous with tests.** Test each behaviour, its edge cases and its failure paths. Check numbers
  against known answers, such as hand-worked cases or simulated data. Long test files are fine.
- **Read tests only as needed.** Read the code being changed and the tests that cover it, not the whole
  suite.
- **A cleanup must not change results.** It passes the tests and reproduces a recorded result before it
  is committed. Long jobs run from committed code, and the commit is recorded with the run.

## 9. Write-ups and figures

- **The analysis has a `methods.md` and a `results.md`** in `docs/`, kept current. Each describes the
  analysis as it now stands, not its history. Update them in the same step as the decision or the
  result, then commit.
- **Both are short and scientific.** They hold only what a scientist needs to understand and judge the
  answer to the analysis's question. They leave out the implementation: code, file paths, flags,
  functions, software set-up, compute and run logistics, which belong in the code and the commit
  messages. Name software and versions only as a paper's Methods would.
  - `methods.md`: the question, and whether each analysis was planned or exploratory; the data; the
    design; the statistical methods, with any setting that changes the result; each decision, its
    reason and what it changes; and the AI use, with the checks actually run.
  - `results.md`: the answer in one or two sentences; the findings behind it, in aggregate tables of
    the estimates with 95% confidence intervals, sample sizes and, where a test was run, exact P values;
    each figure by name; and what the results do not show.
- **Follow Robert's `nature-analysis` skill** for write-ups, figures, legends and source data, and run
  its checker. Where the skill and this file differ, follow the skill and tell Robert.
- **Every figure is four files with one name:** the PNG, the same figure as a vector PDF, a CSV of
  every value plotted and a legend under 250 words. Figures are drawn at Nature size (89 or 183 mm
  wide), with no title, and labels are bare trait names.
