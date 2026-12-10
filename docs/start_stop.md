## Starting and Stopping in the MoT Codes

### The problem

If the retarding force in a flow model has a static component (cohesion or dry friction), motion will only start if the driving forces (gravity and pressure gradients in most cases) exceed the maximum mobilizable static retarding force. The _direction_ of the retarding force is opposite to the resultant of gravitational traction and pressure gradient. If the maximum mobilizable force exceeds the driving force, careless evaluation of the net force would move the mass _against_ the driving force, with friction _increasing_ the energy of the mass. In the stopping phase, the retarding force exceeds the driving force. In models using explicit time stepping, the velocity of the mass will change sign and move in the direction of the retarding force if the time step is chosen too long.

Up to now, the MoT codes have addressed this problem in the following way:

* The mass in a cell at rest will start moving only if the norm of the vector sum of gravitational traction and pressure-gradient force, $\|\mathbf{\tau}_g - \mathbf{\nabla} (h\bar{p})\|$, exceeds the maximum mobilizable static friction, $\mu \rho g_z h$.
* If the flow direction in a cell would change sign within a single time step, the velocity at the end of the time step is set to 0.

sum of cohesion,  and averaged support from trees, $\tau_c + (\mu + \frac{1}{2} n D h) \rho g_z h$. Here, $\tau_c$ is the cohesion stress, $n$ the number of trees per unit (inclined) area, and $D$ the tree diameter.