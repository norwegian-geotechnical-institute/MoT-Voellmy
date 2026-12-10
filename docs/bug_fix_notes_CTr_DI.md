# Bug fixes 

## Introduction

The 23/11/2026 version had a few remaining bugs. I have gone ahead and fixed them - a commit each with an explantation below. The diffs are small and hopefully easy to review - if there is anything you don't agree with let me know and I can remove its fix. 

---

## Commit 84c99ec:

**Bug**

Raster names with numbers or `-` in some cases breaks the read in. 

**Change**

A new `is_number()` function sits beside `str2lc()`. It takes an entry as a number only if the whole of it is one. The nine `sscanf(...) == EOF` tests now call it; nothing else in the code changes.

**What now behaves differently:**

- File names are read as rasters, including names that start with digits such as 2021_mu.asc.  
- A missing raster, or a - where a raster is needed, now stops the run with the code's existing missing-file messages; before, it ran silently with 0.  
- `-` for the bed friction coefficient now means "bed strength constant with depth", as the code's comment says it should.  
- A number followed by other text (e.g. `0.3 # note`) is now taken as a file name and stops the run.  

<span style="color:red">_Accepted._</span>

---

## Commit a72d4b23:

**Bug**

The bending moment formula has a mistake.

**Change**  

The bending moment factor is swapped to (pi/32). Now we compare bending moment on average tree to its strength, the moment (π/32)·MoR·D³ at which the
bending stress at the outer fibres of a round trunk reaches the modulus of rupture.

<span style="color:red">_Accepted._</span>

---

## Commit 92d7a9e:

**Bug**

Asymmetry of the runout in different directions when material is arrested.

**Change**

When a cell at rest is arrested, it now loses only its own remaining momentum (with deposition on, its own remaining material is deposited instead of everything it holds). Momentum and material flowing in from neighbours are kept, whichever comes first in the sweep.

**What now behaves differently:**

On a test path turned to flow south, north, west and east, runout and footprint are now the same in every direction:

| | S / N / W / E runout, cells |
|---|---|
| Before | 76 / 64 / 76 / 49  | 
| After | 76 / 76 / 76 / 76   | 
|Before, deposition on | 76 / 22 / 76 / 13  | 
|After, deposition on | 76 / 76 / 76 / 76  | 

<span style="color:red">_Accepted._</span>

---

## Commit 427d97c:

**Bug**

A leftover debug line in `read_command_file()` printed `A` for every command file of a version before 2026-11-23.

**Change**

The `printf("A\n")` is removed.

**What now behaves differently:**

Only the log; results are byte-identical.

<span style="color:red">_Accepted._</span>

---

## Commit c5b3bbd:

**Bug**

Command files of version 2020-06-23 give a momentum threshold, but it was never tested: the stop criterion took it from versions 2021-10-25 and 2024-09-10 only, so these runs always went on to the end of the simulation time.

**Change**

The stop criterion tests the threshold for all three versions (`ifv <= 3`), as the 2025-05-20 build did.

**What now behaves differently:**

- The 2020-06-23 template on a small test path, with a threshold of 10⁶ kg m/s, now stops at 20.7 s where it ran to the end of its 180 s.
- With a threshold of 0 it still runs to the end.

<span style="color:red">_Accepted._</span>

---

### Commit 8712775:

**Bug**

A raster of the comminution energy stops the run if any value is below 200 J/kg, but a global value given in the command file was taken as it was - 0 included, by which the AvaFrame entrainment model divides.

**Change**

A global value below 200 J/kg now stops the run in the same way (exit 53). The bound is a new constant, `E_COMM_MIN`, used by both checks.

**What now behaves differently:**

- Global values of 0 and 199.99 J/kg stop the run, as a raster of 150 J/kg already did.
- 200 J/kg and above give byte-identical results.

<span style="color:red">_Modified._ If `e_comm_g` is set and smaller than `E_COMM_MIN`, it is raised to `E_COMM_MIN` and a warning message is printed, but the run continues. Similarly, if `read_raster` encounters a value below the threshold, it sets it to `E_COMM_MIN` and the number of cells with increased values is printed after `read_raster()` has finished. `read_raster()` has received an additional argument, which flags whether values below threshold are raised or the run is stopped.
</span>

---

### Commit b5a4cee:

**Bug**

The CEEM was called "CEMM" in a message of `read_init_file()` and in four comments.

**Change**

"CEMM" → "CEEM".

**What now behaves differently:**

Only the log; results are byte-identical.

<span style="color:red">_Accepted._</span>

---

### Commit 261d3e6:

**Bug**

The Makefile's `DATE` still held 2026-05-04, so the binaries of the 2026-11-23 source were named after that date. Its value also kept the blank before the comment on the same line, which split `$(DATE).exe` into two targets: `COMP=windows` linked a binary without `.exe` and a second one called `.exe`. `COMP=static` added `.exe` to a Linux binary and passed `-static` to the compiler only, so the binary was linked dynamically.

**Change**

`DATE=2026-11-23` stands on its own line (the alternative `$(shell date +%Y-%m-%d)` moved to a comment line of its own). The static binary is named `MoT-Voellmy-linux-static.<date>` and linked with `-static`.

**What now behaves differently:**

- `make`, `make COMP=windows` and `make COMP=static` each link one binary, named after the version: `MoT-Voellmy-linux.2026-11-23`, `MoT-Voellmy-win64.2026-11-23.exe` and `MoT-Voellmy-linux-static.2026-11-23`.
- The static binary is statically linked and gives results identical to the dynamic one.

<span style="color:red">_Accepted._</span>

---

### Commit bdaca3b:

**Bug**

A release starting from rest is embedded in the terrain: `z0` is lowered by the depth of the release and, with entrainment, raised by the depth of the snow cover. Both depths are slope-normal, but `z0` was moved by h·cosθ, whereas a layer of slope-normal depth h is h/cosθ thick vertically (as the evolving geometry already takes it). So the release stood out of its pit and the snow surface lay too low. With entrainment and evolving geometry, the snow cover was also added twice - to `z0` by the embedding and again at every time step - while the first time step ran on `z0` alone.

**Change**

`z0` now moves by h·g/g_z = h/cosθ. With evolving geometry, `z0` stays the terrain without the snow cover, and `read_init_file()` lays the snow cover on it in `z` from the start, in place of the copy of `z0` to `z` in `main()`.

**What now behaves differently:**

Read from the solver's own arrays on a small test path (1.5 m release, 0.5 m snow cover):

| | Before | After |
|---|---|---|
| Top of the release above the DEM | up to 0.81 m | 0 |
| Snow surface against DEM + b/cosθ, fixed geometry | up to 0.28 m low | exact |
| The same, evolving geometry, after the first update | up to 0.50 m off (snow counted twice) | within 2 mm |

- Every run that starts from rest changes, as the release now starts in a deeper pit: on the test path the footprint shrank from 1,253 to 1,209 cells. The runout is still the same in all four flow directions.
- The evolving surface takes cosθ from its own slope rather than the DEM's, which leaves millimetre differences from a fixed geometry - enough to change h_max locally by up to about 1 m, as tilting the DEM by 2 mm also does. With cosθ taken from the DEM instead, a run without erosion gives identical results with evolving and with fixed geometry.

<span style="color:red">_Modified._ The missing factor 1/cos _θ_ is included as proposed. The proposed modifications to the topography are also essentially accepted. To make the code a little easier to understand, it is structured with `if (!erosion) {...;} else if (erosion && !dyn_surf) {...;} else if (erosion && dyn_surf {...;}`. In the case of erosion, `z0` is lowered by (_h_<sub>0,_ij_</sub> − _b_<sub>ij</sub>) / cos _θ<sub>ij</sub>_ and then _b_<sub>_ij_</sub> set to 0 where _h_<sub>0,_ij_</sub> > 0. In this way, the slab does protrudes above the surrounding _z<sub>0</sub> but is flush with the snow surface. If the surface changes are tracked, _z<sub>ij</sub>_ = _z_<sub>0,_ij_</sub> in the release area but is _b<sub>ij</sub>_ / cos _θ<sub>ij</sub>_ above it otherwise.
</span>

---

### Commit b9f5707:

**Bug**

Broken trees fall (their braking decays) only in cells of the active domain, which covered the cells with moving flow alone. Once the flow had passed, the trees broken in its wake stopped falling and stayed partly standing in the results (`nD_min`). `decay_const`, whose 0 marks a standing forest, was also never initialised.

**Change**

The active domain (`update_boundaries()`) also covers the cells whose trees are still falling, and `decay_const` is set to 0 when the forest is read.

**What now behaves differently:**

- On the test path with a band of forest across the track (15 cm trunks, MoR 50 MPa, decay coefficient 0.03 m/s), 85 of the 187 cells whose trees broke had stopped falling part-way (median 22 % of their standing density); now all 187 fall.
- The flow is unchanged (byte-identical maxima), as are all runs without falling trees.
- Trees still stop falling when the run ends.

<span style="color:red">_Modified._
Forest boundaries `i_minf`, `j_minf`, `i_maxf` and `j_maxf` have been introduced; they are determined in `read_init_file()` and used when writing the `nD`-field at time slices and at the end. This keeps the computational domain potentially smaller while still allowing the trees to fall even after the avalanche has passed. At the end of the run, `nD[i][j]` is set to `nD_min` wherever `decay_const[i][j] > 0` before the final write-out.</span>

<span style="color:red">When there is more time, the modeling of avalanche--forest interaction should be revisited – the present model was a quick attempt to prevent NAKSIN from being overly optimistic when accounting for forest effects on the run-out. Forest stands have a certain spread in the thickness of the trees, which means that thin trees will be broken at much lower pressure than thick ones. Especially in small-to-moderate size avalanches, some trees may remain even if the majority is broken. The challenge is to find approximations that improve the model significantly without making computations much slower.</span>

---

## Not changed

Line numbers refer to `MoT-Voellmy.2026-11-23.c` on the branch `Bugfixes`.

### Cohesion

For moving snow, the RAMMS mode matches Bartelt et al. (2015), Eqn 29, S = μN + (1 − μ)N₀(1 − e^(−N/N₀)) (`source_terms()`, line 758). For snow at rest it doesn't: the start-up test of a cell at rest in `main()` adds the full N₀ (line 540). That is the constant-cohesion form S = c + μN (their Eqn 25), which the paper rejects because it doesn't fall to zero as the load does. The comment "Need to modify the Coulomb friction force as well!" (line 760) also looks out of date.

<span style="color:red">_Implemented._ The RAMMS formulation of cohesion is now also used in the restart test. Its theoretical justification is another question...</span>

### Deposit array initialisation

- The deposit array `d` is never set to zero: the loop meant to clear it in `read_init_file()` (line 1295) runs before the active domain is set, so it covers no cells. Results are fine in practice because freshly allocated memory is zero, but it is undefined behaviour.

<span style="color:red">_Removed._ This piece of code was left behind a long time ago. It is now replaced by an empty statement as a reminder that some code should eventually be added here.</span>

<span style="color:red">Generally, I have considered replacing `malloc()` in the initialization of arrays by `calloc()` but hesitated because it might incur extra work for the arrays that need not be zeroed initially, and I misunderstood that the memory would not be allocated contiguously so that pointer arithmetic would become impossible. More research on the Internet revealed, however, that `calloc()` also allocates memory blocks contiguously. Moreover, Linux-systems know which memory pages need to be zeroed and which are clean, and Windows systems run a background process that proactively zeroes deallocated memory blocks. Thus, this road seems to be open in the end.</span>
