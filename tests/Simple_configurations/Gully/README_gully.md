## Long Straight Gully

The gully has a length of 5 km, a bottom width of 45 m and an inclination of 26.5°. The drop height is 2.5 km. In a *vertical* section, the sides have a slope angle of 45°. The horizontally projected cell size is 5×5 m². The release area comprises the third row of cells from the top over the width of the gully bottom (9 cells), the release thickness being 1.0 m.

This configuration is designed for studying two aspects of the code:

- If a pure Coulomb friction law or the PCM friction law is used, the decelerating bed shear stress is proportional to the flow thickness. This allows to test whether the the center-of-mass velocity evolves as in the corresponding block model.
- If the Courant–Friedrichs–Lewy (CFL) number is set precisely to 1.0, the simplified Method of Transport should move all the mass in each cell precisely to the cell's downstream neighbor within a time step, i.e., there should be no diffusion. This behavior is contingent on the vanishing of the pressure gradient at the boundary between "dry" and "wet" cells. However, it is to be expected that rounding errors induce diffusion as the flow progresses.