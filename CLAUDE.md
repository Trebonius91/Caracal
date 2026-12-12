# CLAUDE.md — Caracal coding conventions

Caracal is a Fortran 90 code (`src/*.f90`, built with `src/Makefile` via `mpifort`)
for RPMD, rate constants and black-box PES generation (QMDFF, EVB, MLIPs).
All new or modified Fortran code **must be stylistically indistinguishable from
the existing code**. The rules below were derived from statistics over the ~340
source files in `src/`; when in doubt, copy the style of the surrounding
code in the file you are editing.

Files that are generated or that come from external code (`copyc6.f90`,
`egrad_malon.f90`, `main_h2co.f90`, `src/aenet/`, `external/`) are not models
for style. Do not reformat them, and do not reformat existing code at all:
change only what the task needs.

---

## 1. Source form and layout

- Free-form Fortran 90, one program unit (subroutine/function/module/program)
  per file, file name = unit name (`calc_com.f90` → `subroutine calc_com`).
- **Lowercase everything**: keywords, intrinsics, variables (`if`, `call`,
  `implicit none`, `real(kind=8)`). Uppercase appears only inside string
  literals (keyword names such as `'RPMD_BEADS '`, messages) and in a few
  physics names (`R_inf`, `Red`, `R_f`).
- **No indentation at the top level** of a unit: declarations, statements and
  `use`/`implicit none` start in column 1.
- **Indent each nested block by 3 spaces** (`do`, `if`, `select`):
  ```fortran
  do i=1,natoms
     do j=1,3
        com(k,j)=com(k,j)+mass(atom)*coords(j,atom)
     end do
  end do
  ```
- No tabs. Keep lines ≲ 100 characters (hard limit 132).
- Blank lines are used sparingly; one or two blank lines may separate logical
  sections. Leave a blank line before the final `return` / `end subroutine`.

## 2. Statements and operators

- Block ends are written as two words: `end do`, `end if`, `else if`,
  `end subroutine name`, `end function name`, `end module name`.
  Never `enddo`, `endif`, `elseif`.
- `end subroutine`/`end function`/`end module`/`end program` always repeat the
  unit name.
- Relational operators: **old-style dotted forms** `.eq. .ne. .lt. .gt. .le. .ge.`
  with spaces around them: `if (rank .eq. 0) then`. Do not use `== /= < >`.
  Logical operators `.and. .or. .not.` likewise spaced.
- `if` always has a space before the parenthesis: `if (cond) then`,
  `else if (cond) then`. Single-line `if (cond) exit` is fine for short actions.
- **Assignments without spaces** around `=`: `s0=0.d0`, `nbeads=1`,
  `use_rpmd=.true.`. (Spaced `a = b` exists but is the minority style; match the
  local block if it already uses it.)
- `do` loops without spaces: `do i=1,natoms`, `do j=i+1,sum_reacs`.
- Arithmetic is written compactly without spaces: `s1=s1+(break_act(i)-break_ref(i))/real(break_num)`.
  Commas in argument lists have no following space: `call calc_xi(coords,xi_ideal,xi_act)`.
- Line continuation: trailing `&` **and** a leading `&` on the continued line,
  the continued line indented further than the statement:
  ```fortran
  r_eds(i,j)=sqrt(Red(1,i,j)*Red(1,i,j) + Red(2,i,j)*Red(2,i,j) &
     & + Red(3,i,j)*Red(3,i,j))
  ```
- Real literals use lowercase `d` exponents: `0.d0`, `1.0d0`, `2.0d0`,
  `1.d-14`. (Do not use `_dp` kinds.)
- Use `exit` to leave loops; do not introduce new `goto`/numbered `continue`
  labels (they only exist in legacy QMDFF code).

## 3. Declarations

- `implicit none` directly after the `use` statements, in every unit.
- Order at the top of a unit: `use` lines (one module per line, e.g.
  `use general`, `use evb_mod`, `use pbc_mod`), then `implicit none`, then
  declarations, then (if MPI is needed) `include 'mpif.h'`.
- Types and syntax (no spaces around `::`):
  - `real(kind=8)::x` — never `real*8` or `double precision` in new code
  - `integer::i,j,k`
  - `logical::exist`
  - `character(len=120)::record` (strings for keyfile lines/filenames are
    usually `len=80` or `len=120`)
- Several variables of the same type may share one line:
  `integer::i,j,k,l  ! loop indices`.
- Arrays: explicit shape on the variable name, `real(kind=8)::coords(3,natoms)`.
  Allocatables: `real(kind=8),allocatable::force_avg(:)` or
  `real(kind=8),allocatable::q_i(:,:,:)`. Allocate with `allocate(...)` in the
  body, and `deallocate` when temporary.
- Dummy arguments are declared like local variables, **without `intent`**,
  usually sized by global module variables (`natoms`, `nbeads`).
- Constants: `real(kind=8),parameter::d_crit=6.5d0` or the older
  `parameter(k_B=0.316679D-5)` form next to the declaration.
- Most declarations carry a short trailing comment explaining the variable:
  `real(kind=8)::xi_ideal  ! the reference xi value (for recrossing)`.
- Global state lives in modules (`general`, `evb_mod`, `pbc_mod`, …): plain
  module variables with a `!` comment block above each group, no `contains`,
  no derived types, no `private/public`. New global flags/settings go into the
  matching module (`general.f90` for program-wide settings).

## 4. Comments

Comments are dense (roughly every 3–10 lines of code have a comment block).

- **Comment blocks** start in column 1, are framed by a lone `!` line above and
  below, and the text is indented after the `!` (5 spaces at top level, 4 or so
  inside routines). Text is a plain sentence, often starting lowercase or
  uppercase, frequently without final period:
  ```fortran
  !
  !     Read in the potential energy surface
  !
  call read_pes(rank)
  ```
  Multi-line explanations continue with one extra space of indent on
  following lines:
  ```fortran
  !
  !     If write_trajs is false, set the writing frequency to an extremely
  !      low value such that in reality, no frames are written
  !
  ```
- Comment blocks stay in column 1 even inside indented code.
- **Inline comments** use `  ! text` (two spaces, `!`, one space) after
  declarations and occasionally after statements.
- Inside long `if`/`else if` keyword chains, each branch is preceded by a
  one-line `!    Description` comment.
- Major sections can be marked with
  `!    ####...` / `!!!!...` banners or `!-------- Title --------` lines.
- Disabled code is kept as commented code (`!call foo(x)`, `!   write(*,*) ...`)
  rather than deleted; debug prints are commented out the same way.

### File / unit header

Every file starts with the CARACAL MIT license box (copy it verbatim from an
existing file, e.g. `src/calc_com.f90` lines 1–26, updating the year), then a
blank line and the unit description:

```fortran

!
!     subroutine calc_com: Calculate the center of masses for
!      both reactants in the bimolecular reaction model or more
!      reactants if another model shall be used
!
!     part of EVB
!
subroutine calc_com(coords,com)
```

- `function name: ...` / `module name: ...` analogously.
- `!     part of EVB` or `!     part of QMDFF` (or `part of others`) names the
  component the routine belongs to.
- Main programs and modules use the Tinker-style box instead:
  ```fortran
  !
  !     #################################################################
  !     ##                                                             ##
  !     ##  program stick_coeff -- sticking coefficients on surfaces   ##
  !     ##                                                             ##
  !     #################################################################
  !
  !     "stick_coeff" calculates the sticking coefficient of an arbitrary
  !     diatomic molecule on an arbitrary surface
  !
  ```

## 5. Subroutine structure

```fortran
subroutine name(arg1,arg2,...)
use general
use evb_mod
implicit none
integer::i,j          ! loop indices
real(kind=8)::arg1(3,natoms)  ! the actual coordinates
...
!
!     Comment block for step 1
!
...code...

return
end subroutine name
```

- Prefer subroutines; functions are used only for small scalar helpers
  (`real(kind=8) function vecnorm_loc(r,n,inorm)`), result assigned to the
  function name.
- Explicit `return` before `end subroutine` is common (optional).
- New `.f90` files must be added to the object lists in `src/Makefile`.

## 6. Input (keyfile) handling

Keywords are read from the global `keyline(:)` array (filled by `getkey`) with
this exact idiom:

```fortran
do i = 1, nkey_lines
   next = 1
   record = keyline(i)
   call gettext (record,keyword,next)
   call upcase (keyword)
   string = record(next:120)
!    Number of RPMD beads
   if (keyword(1:20) .eq. 'RPMD_BEADS ') then
      read(record,*,iostat=readstat) names,nbeads
      if (readstat .ne. 0) then
         write(*,*) "Correct format: RPMD_BEADS [Number of RPMD beads]"
         call fatal
      end if
!    If trajectories shall be written
   else if (keyword(1:15) .eq. 'WRITE_TRAJS ') then
      write_trajs=.true.
   end if
end do
```

- Keyword strings are uppercase in single quotes with a trailing blank.
- Block sections use `KEYWORD {` … `}` and an inner `do j=1,nkey_lines-i` loop.
- Set default values before the loop, validate after it.
- Every new keyword must also be documented in `src/help.f90` (in the
  `write(*,*) " * KEYWORD [args]: description"` list of the respective
  program) and, where relevant, in the LaTeX manual (`manual/`).

## 7. Error handling and output

- Fatal errors: print an explanatory message with `write(*,*)`, then
  `call fatal` (never a bare `stop` in new code, except after `call help`).
  ```fortran
  if (nstep .lt. 1) then
     if (rank .eq. 0) then
        write(*,*) "The number of MD timesteps must be greater than zero!"
     end if
     call fatal
  end if
  ```
- Messages are full sentences in double quotes, often ending with `!`, often
  naming the keyword to fix (`"Please give the ENER_REF keyword!"`).
  Multi-line messages continue with a leading space: `write(*,*) " NVE, NVT or NPT."`.
- Read errors: `iostat=readstat` + `if (readstat .ne. 0) then ... call fatal`.
- Missing files: `inquire(file=trim(fname),exist=lexist)` then
  `if (.not. lexist) then ... call fatal`.
- In MPI programs, guard all printing and file writing with
  `if (rank .eq. 0) then`.
- Console output: `write(*,*)` for plain text; formatted output with inline
  format strings: `write(*,'(a,f15.8,a)') "   * beta = ",beta," 1/hartree"`.
  No separate `format` statements in new code.
- Files: fixed unit numbers in `open`, with explicit status:
  `open(unit=15,file="calc_rate.log",status="replace")`,
  `open(unit=19,file=fname,status="old",iostat=readstat)`; always `close(unit)`.
  Check that the unit number is not already used in the same program.
- Internal units are atomic units (bohr, hartree); convert with the global
  constants (`bohr`, `evolt`, `hartree`, `joule`) at I/O boundaries.

## 8. Naming

- `snake_case`, lowercase, descriptive but short: `num_traj`, `coll_ener`,
  `bond_crit`, `e_pot_avg`, `q_i_initial`, `dxi_act`, `xyz2`.
- Loop indices: `i,j,k,l`; atom indices `atom`, `atom1`, `atom2`.
- Suffixes: `_act` (current value), `_avg`, `_init`, `_ref`, `_num`, `_file`;
  prefixes `use_` for program switches (`use_rpmd`), `d`/`d2` for derivatives
  (`dxi_act`, `d2xi_act`), `num_`/`n` for counts.
- Logical flags are plain nouns/adjectives (`periodic`, `write_trajs`,
  `fix_atoms`).
- Gradient routines are named `egrad_<method>`, initializers `<method>_init`,
  modules `<topic>_mod` or plain names (`general`).

## 5. Change documentation
- Maintain a file named `changelog_ai.txt` in the root
  directory of the project.
- Document every task that results in modifications to
  the project files.
- Append a new entry to the end of the changelog after
  completing each task.
- Each entry must contain:
  1. Current date and time (YYYY-MM-DD HH:MM:SS).
  2. Git hash of the current state and commit name/description
     (see section 6).
  3. Original user request, quoted verbatim.
  4. Brief summary of the implemented changes.
  5. List of all created, modified, renamed or deleted files.
  6. Affected line numbers in each modified file.
  7. Names of affected functions, subroutines or modules.
  8. Detailed description of each individual modification
     and its purpose.
  9. Scientific and numerical assumptions, if applicable.
  10. Potential side effects or compatibility issues.
  11. Compilation and testing performed, including results.
  12. Remaining limitations or unresolved issues.
- For modified files, report line numbers as they appear
  after the modifications. For deleted code, report the
  original line numbers and identify them as such.
- Determine line numbers from the actual source files
  rather than estimating them.
- Document all modifications, including minor bug fixes,
  formatting changes and changes to comments.
- Never overwrite, shorten or delete previous changelog
  entries.
- Do not document modifications to changelog.txt itself.
- Do not claim that compilation or testing was successful
  unless it was actually performed.
- If a task is interrupted or only partially completed,
  document the changes already made and mark the entry
  as incomplete.
- Before completing a task, verify that all modifications
  have been documented in changelog.txt.

## 6. Git version control
  
### 6.1 Branch management
- Perform all AI-assisted development on the claude-dev
  branch or explicitly approved feature branches.
- Before modifying any files, verify the current branch
  and inspect the working tree using git status.
- Never modify the main branch directly.
- Never merge changes into main without explicit
  user approval.
- Do not overwrite or include pre-existing user changes 
  in AI-generated commits.

### 6.2 Commit policy
- Create a separate Git commit after each completed
  development task.
- For larger tasks, create additional commits after
  logically distinct implementation steps.
- Each commit should represent a coherent and preferably
  compilable state of the program.
- Prefix all AI-generated commit messages with [Claude].
- Use descriptive commit messages explaining the purpose
  of the modification.
- Include the corresponding `changelog_ai.txt` entry in
  the same commit.
- Record the original user request, relevant scientific
  assumptions and testing status in the changelog.
- Stage only files modified as part of the current task.
- Review the Git diff before creating a commit.

### 6.3 Remote repository
- Push completed commits to origin/claude-dev only
  after explicit user approval.
- Never push directly to main.
- Never use force-push.
- Never rewrite, amend, squash or delete existing
  commits without explicit user approval.
- Never commit credentials, private data, compiled
  binaries or large simulation output files.

### 6.4 Final verification
- Report the commit hash after each completed task.
- Report whether the commit has been pushed to GitHub.
- Clearly report compilation failures, failed tests
  and incomplete implementations.
- Do not conceal failed implementations by deleting
  their commit history.

### 6.5 Git commit attribution
- Do not add Claude, Anthropic or any other AI model
  as a co-author in Git commit messages.
- Never include AI-related Co-Authored-By trailers.
- Preserve the existing Git author and committer
  configuration.
- Identify AI-assisted commits using the [Claude]
  prefix in the commit message.
- Document AI-assisted modifications in the private
  `changelog_ai.txt` file.
- Before completing a task, verify that the commit
  message does not contain AI co-author trailers.

## 7. Token-efficient testing
- Prefer local computational tools and scripts over 
  LLM-based processing of large datasets.
- Never read complete trajectory files or large simulation 
  output files unless strictly necessary.
- Use Python, grep, awk, or other shell utilities to 
  extract relevant numerical results.
- Summarize test results using compact numerical 
  metrics.
- Only inspect detailed output when a test fails or 
  unexpected behavior is detected.
- Avoid excessive polling of long-running processes.
