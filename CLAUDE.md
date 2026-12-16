# ARD GSEM outside UK Biobank: standing instructions for Claude sessions

This file applies to every session on this analysis: the folder
`/mnt/sdg/robert/ardmr/GSEM-fin-first-then-ukb` and its repository worktree `code/` (ARD-GSEM, branch
`fin-first`). The principles are those of Robert's PRS-benchmark project (its CLAUDE.md of 2 Dec 2026),
kept where they carry over. Rules about that project's models, GPUs, seeds and checkpoints were left out.

**Started (Robert, 16 Dec 2026: "yes, go with all four, then launch on 30 cores").** The hold of 9 Dec is over. Every rule was
fixed and coded first (`nonukb/PLAN.md` section 5.3) and the disease list frozen (`nonukb/checks/frozen_map.sha256`). Do not change
a rule, a threshold or a match after seeing a result; if one has to change, raise it with Robert and report it as a departure. The
All of Us files are in `data/allofus/` as delivered (never in `aou/`, which links into this repository).

**A new model, and no UK Biobank until the evaluation (Robert, 15 Dec 2026).** Discovery is FinnGen, MVP and
All of Us only. The factors are chosen by EFA and CFA on those data and frozen; UK Biobank then replicates
and evaluates the frozen model, every frozen factor is reported whatever it shows, and it is the only
replication. This is not a re-run of the 2026 UK Biobank analysis: never read, cite, reuse or compare with
its results, thresholds, factors, loadings, indicator lists or files (`GSEM/output`, `GSEM/docs`,
`GSEM/manifest`, `GSEM-finn-ukb-mvp` except its Python environment) in code, plan or write-ups. From `GSEM/` only `reference/` (panels)
and `tools/` may be read. `assert_no_ukb_discovery()`, the munge header check and
`tests/testthat/test-no-ukb-discovery.R` enforce this; keep them passing. One use Robert accepted: the
ICD-10 overlap that matches phenotypes weights codes by UK Biobank diagnosis counts.

**The disease list is a rule, not a choice (Robert, 16 Dec 2026, option B).** GBD's main disease level, with four exclusions
wherever GBD files them: no infectious disease; no symptom or sign, diseases only; no disease defined by an exposure (silicosis,
coal workers' lung, pressure ulcer, contact dermatitis, liver disease by cause); no medical procedure or its after-effects (past treatment, implants). `nonukb/scripts/build_indicator_list.py` applies it. Robert reviewed all 44 matches one by one
on 16 Dec 2026, before any factor model; 41 diseases remain. Never add or drop a disease by hand: change the rule with Robert, or
record a departure in the script with its reason. **The one source of truth for what is age-related is our own scan of GBD's 285 causes, levels 2
to 4** (`nonukb/map_draft/gbd_causes.tsv`; Robert, 16 Dec 2026, evening). Every choice has to fit it. Do not look up other definitions of
age-related disease, and do not bring in other data on incidence by age.

## 1. Launch long jobs detached, so they outlive the session

A Claude session's own background tasks die when the session ends, whether by a restart, a crash or a
closed chat.

- **Detach anything longer than a few minutes.** That covers downloads, alignments, LD-score regression,
  factor GWAS, score weights, test suites and waiters. Never use the Bash tool's `run_in_background` for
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
- **Stop jobs by PID.** `pkill -f` and `pgrep -f` match the shell that runs them whenever the pattern
  appears in its command line. Stopping a wrapper does not stop its children, so look for orphans.
- **Never rewrite a script in place while it runs.** Bash and Rscript read the file as they go. Write a
  new file and `mv` it over the old one.

## 2. A shared machine (doraemon6)

- **CPU:** this analysis may use up to 30 cores (Robert, 16 Dec 2026; 10 before). Set the thread counts of every
  job (`OMP_NUM_THREADS`, BLAS, data.table) and run it under `nice`. Other sessions and other users run
  jobs here; never stop one that is not this analysis's.
- **Never use the system's temporary disk (`/tmp`) for data (Robert, 16 Dec 2026).** It is the server's system
  disk; filling it breaks the machine for everyone. On 16 Dec sixteen parallel R jobs did, because R unpacks
  every `.gz` it reads through a pipe into its temporary folder. Start every job with
  `TMPDIR=<analysis folder>/data/tmp`, keep scratch files there too, and empty it afterwards. `assert_tempdir()`
  refuses to run otherwise. Before running jobs in parallel, work out what each one writes, and where.
- **Disks:** only `/mnt/sdg` is writable. Its free space swings by hundreds of GB, so stream downloads,
  keep only the columns and variants in use, and refuse to start a large write when little space is
  left. `/mnt/sdh` holds the lab's genotypes and is slow while other jobs read it.

## 3. Data governance

- **UK Biobank (application 15181) is the hold-out.** No UK Biobank individual-level data are touched
  before the model and the score weights are frozen. One exception (Robert, 16 Dec 2026, decision 42): UK Biobank genotypes, no
  phenotypes, give the LD reference for fine-mapping, which feeds neither the scores nor the benchmarking. UK Biobank summary statistics are used only to
  replicate a frozen model, never to choose diseases, thresholds or the number of factors; the UKB-PPP protein QTLs also serve
  colocalisation (decision 43). No file or
  column that contains UK Biobank enters discovery; in FinnGen's files these are `ukbb_*`,
  `all_inv_var_meta_*`, `leave_fg_*` and `leave_MVP_*`.
- **What may leave a run:** never print, return or commit an identifier, a genotype or a phenotype
  value. Committed tables hold aggregates only, and no statistic that describes one participant (a
  maximum, a minimum).
- **Small counts are written `<10`.** A count of 1 to 9 UK Biobank participants, in a table, a note or a
  chat reply, is written `<10` ("fewer than 10" in prose), never the number. Zero stays 0. A hidden count
  must not be recoverable by subtraction. For All of Us the limit is 20: no count of 1 to 20
  participants, and nothing from which one can be derived.
- **Summary statistics from the cohorts** (FinnGen, MVP, All of Us) live under `data/` and are never
  tracked by git. All of Us results leave its Workbench only through its own approval, which Robert
  handles.
- **Requests to outside services carry nothing personal:** no name, email or project detail. Fetch
  politely, with one connection, pauses and a plain client name.
- **A permission refusal is not a puzzle to work around.** That includes a site that refuses automated
  readers. Finish everything else and tell Robert exactly what is needed.

## 4. Git

- **Where:** the repository is ARD-GSEM, and this analysis works in the worktree `code/` on branch
  `fin-first`. Everything tracked for the analysis is under `nonukb/`, and the analysis folder links to
  it. A new file worth keeping goes there, not beside the data.
- **Commit after each verified step, and push it straight away.** Push regularly, public repositories
  included, to the repository's own remote only, and never force (Robert's rule in the PRS-benchmark
  project, 21–22 Nov 2026; carried over here on 9 Dec 2026). A push that fails is reported, then worked
  around only if Robert agrees.
- **Read what is staged before each commit.** Nothing from `data/`, `refs/` or `pilot/`, no reference
  download, no participant-level value, no small count.
- **The main GSEM checkout belongs to other sessions.** Never switch branches or edit files there.
- **Other sessions' files:** leave their untracked work and memory notes alone. Edit shared notes with
  exact replacements, never by rewriting the whole file.
- **Deleting:** look at a target before deleting it. Guard every variable in `rm` with `"${VAR:?}"`, or
  use literal paths.

## 5. How Robert wants analyses done

- **Plan before code.** Lay out the choices and the agreed design in the plan, with decisions raised in
  its decision table, then implement. Once a plan is agreed, carry on without asking permission, and
  lead every report with what doesn't make sense or can't be done.
- **Look before planning.** Check for existing results first, in the earlier GSEM outputs, `pilot/` and
  `data/`, and say what they already cover.
- **Simple and immediately credible** (Robert, 8 Dec 2026). No special complexity unless it makes the
  analysis easier for a reviewer to accept. Weigh an optional step by what it buys in fit or
  significance and by whether it will need explaining against the earlier analysis. Apply one rule to
  every cohort and every disease.
- **Fix the rules before the data they apply to are seen.** Write thresholds, candidate models and
  selection rules into `methods.md` first, and say there which analyses were planned and which are
  exploratory.
- **Robert decides; Claude proposes.** Record each decision with who made it and when. Mark anything
  Claude chose as a proposal until Robert confirms it, and never write that he checked something unless
  he did.
- **Document every mapping judgement (Robert, 16 Dec 2026).** `nonukb/mapping.md` records the maps in use, with
  versions, and every judgement about a bad match or an implausible code: what, why, its effect, who decided and
  when. Enter a new one the day it is made, and in the script that applies it. After any change to a match, rerun
  `nonukb/scripts/check_mapping.py` and read what it flags.
- **Say how each fact is known.** Tell apart what was verified here, what a source states and what came
  second-hand, and name what was not checked.
- **Answer in plain English, and briefly.** Everyday words first; explain or avoid terms of art; name a
  file, flag or function only when Robert has to go there. Lead with the result or the problem in a
  sentence or two, and list only what he must act on. Chat and documents alike.

## 6. Checks before trust

- **Check a method against a known answer before using it:** a published number, or a result already
  on record. Here, our meta-analysis reproduces FinnGen's published one, and our processing of MVP
  reproduces FinnGen's MVP columns.
- **Check a file against its source before building on it:** sample sizes, genome build, effect allele
  and direction of effect. The same name can hide a different analysis.
- **Before trusting a choice, check it.** Recomputing the chosen result must reproduce the number it was
  chosen by.
- **Selection on the same data is optimistic.** Explore on one part and confirm on another, and report
  what was selected and from how many.

## 7. Where things are

- **Memory:** `~/.claude/projects/-mnt-sdg-robert-ardmr/memory/MEMORY.md` holds decisions, data
  locations and traps.
- **Plan, methods and results:** `nonukb/PLAN.md`, `nonukb/methods.md` and `nonukb/results.md`.
- **Phenotype maps and judgements:** `nonukb/mapping.md`.
- **Scripts and tables:** `nonukb/scripts/`, `nonukb/map_draft/` and `nonukb/aou/`.
- **Data:** `data/`, `refs/` and `pilot/` in the analysis folder, untracked.
- **Pipeline code:** `R/`, `config/` and `tests/` in this repository, inherited from the UK Biobank
  analysis and adapted here.
- **Skills:** `nature-analysis` for write-ups and figures, `GSEM` for Genomic SEM. Load them before
  that kind of work.

## 8. Lean code, thorough tests

Every session reads this code into a limited context, so each line of code has a cost. Keep the code
small and spend the effort on tests.

- **Write the least code that does the job.** Add no options, wrappers or layers that nothing uses yet.
  Reuse a function before writing a new one. Delete dead code and unused flags rather than keep them.
- **Keep comments and docstrings short.** A comment says why, in a line. The full reasoning for a
  scientific decision goes in `methods.md`, and for an implementation choice in the commit message, not
  in the code.
- **Be generous with tests.** Test each behaviour, its edge cases and its failure paths. Check numbers
  against known answers, such as hand-worked cases or simulated data. Long test files are fine.
- **Read tests only as needed.** Read the code being changed and the tests that cover it, not the whole
  suite.
- **A cleanup must not change results.** It passes the tests and reproduces a recorded result before it
  is committed. Long jobs run from committed code, and the commit is recorded with the run.

## 9. Write-ups and figures

- **Every analysis gets a `methods.md` and a `results.md`** in its own folder, kept current. Each
  describes the analysis as it now stands, not its history. Update them in the same step as the decision
  or the result, then commit.
- **Both are short and scientific.** `methods.md` has no word cap (Robert, 16 Dec 2026): add what is
  needed, kept scientific and concise. They hold only what a scientist needs to understand and judge the
  answer to the analysis's question, at the length of a paper's Methods or Results subsection. They
  leave out the implementation: code, file paths, flags, functions, software set-up, compute and run
  logistics, which belong in the code and the commit messages. Name software and versions only as a
  paper's Methods would.
  - `methods.md`: the question, and whether the analysis was planned or exploratory; the data; the
    design; the statistical methods, with any setting that changes the result; each decision, its
    reason and what it changes; and the AI use, with the checks actually run.
  - `results.md`: the answer in one or two sentences; the findings behind it, in aggregate tables of
    the estimates with 95% confidence intervals, sample sizes and, where a test was run, exact P values;
    each figure by name; and what the results do not show. With no results yet, it says so.
- **Follow Robert's `nature-analysis` skill** for write-ups, figures, legends and source data, and run
  its checker on the analysis folder. Where the skill and this file differ, follow the skill and tell
  Robert.
- **Every figure is four files with one name:** the PNG, the same figure as a vector PDF, a CSV of
  every value plotted and a legend under 250 words. Figures are drawn at Nature size (89 or 183 mm
  wide), with no title, and labels are bare trait names.
