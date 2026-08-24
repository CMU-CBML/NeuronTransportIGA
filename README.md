# NeuronTransportIGA
NeuronTransportIGA performs material transport simulation in complex geometry of neurons using isogeometric analysis (IGA)

## Dependencies
* *[TREES toolbox](http://www.treestoolbox.org/)* (install separately under `meshgeneration/`; it is not vendored in this repository)
* *[Eigen](http://eigen.tuxfamily.org/index.php?title=Main_Page)*
* *[METIS](https://github.com/KarypisLab/METIS)*
* *[PETSc 3.6.1](https://www.mcs.anl.gov/petsc/)*

## User guide
The package contains four subfolders for different stages of the simulation workflow. 
User should follow the steps to finish the whole simulation workflow:


### 1. meshgeneration (Matlab)

* **Description:** this code is used to smooth the neuron skeleton and generate hexahedral control mesh for IGA simulation.
* **Input:**
    * \*.swc (neuron skeleton information)   
    * mesh_parameter.txt (parameter settings for generating the mesh)    
* **Output:**
    * controlmesh.vtk (control mesh file)
* **To run:**
1. Download *[TREES toolbox](http://www.treestoolbox.org/)* and put it inside the meshgeneration directory.
2. Use *TreeSmooth.m* as the code for smoothing neuron skeleton and generate *\*_smooth.swc* file. User need to set smooth parameters in *mesh_parameter.txt* and input/output path in *TreeSmooth.m*.
3. Use *Hexmesh_main.m* as the code to generate the mesh for smoothed skeleton. User need to set bifurcation refinement parameters in *mesh_parameter.txt* and input/output path in *Hexmesh_main.m*.
* **Notes:**
1. The neuron skeleton dataset can be downloaded from *[NeuroMorpho.org](http://neuromorpho.org/)*. Before using the downloaded dataset, user needs to visualize the skeleton using TREES Toolbox and check the skeleton to make sure the geometry only has bifurcation structure and has no overlap. The bad geometry needs manually modifying before smoothing.
2. In *mesh_parameter.txt*, user need to set five parameters:
    * n_noisesmooth:      set iteration steps for noise smoothing, default: 100
    * ratio_bifur_node:   set bifurcation nodes smooth ratio, range: 0 to 1
    * ratio_noisesmooth:  set noise smooth ratio, range: 0 to 1
    * seg_length:         set the Bezier smooth segments length, the value mainly depends on the neuron scale
    * ratio_refine:       set the parameter used to calculate the refinement around bifurcation region range: 0 to 1 
3. `Hexmesh_main.m` checks every hexahedron at its corners and four Gauss points per axis, limits unsafe bifurcation-point moves, and stops before writing an invalid mesh. The built-in acceptance floor is scaled Jacobian `1e-3`; for production, also inspect the mesh in ParaView and target a minimum scaled Jacobian above `0.1` when practical.
          
### 2. spline_src (C++)

* **Description:** this code is used to construct truncated hierarchical tricubic spline and extract Bezier information for IGA based on the input controlmesh.
* **Input:**
    * controlmesh.vtk (control mesh file)
* **Output:**
    * bzpt.txt (Bezier point information)
    * cmat.txt (The matrix from Bezier extraction)
    * bzmeshinfo.txt (Bezier element connectivity, used for mesh partition)         
* **To compile:** (requires *[Eigen](http://eigen.tuxfamily.org/index.php?title=Main_Page)*)

    ` >> make`

* **To run:**

   ` >> ./spline <meshfilepath>` 

   `meshfilepath` is the path that contains *controlmesh.vtk*

   Example: 

   `>> ./spline ../example/bifurcation/`

### 3. METIS (C++)

* **Description:**
    The stand-alone `mpmetis` program from
    *[METIS](https://github.com/KarypisLab/METIS)* is used to partition the
    mesh for parallel computing. The Navier-Stokes and transport solvers read
    the partition file produced by `mpmetis`; they do not link directly to the
    METIS library, so the METIS source tree should not be copied into this
    repository.

* **Finding or installing `mpmetis`:**
    Check whether it is already available:

    ` >> command -v mpmetis`

    On PSC Bridges-2, the system installation is available at
    `/usr/bin/mpmetis`. On other systems, install METIS using the local package
    manager or follow the build instructions in the
    *[official METIS repository](https://github.com/KarypisLab/METIS)*. Confirm
    the installation with:

    ` >> mpmetis -help`

* **Input:**
    * bzmeshinfo.txt  (Bezier mesh information)
* **Output:**
    * bzmeshinfo.txt.epart.nparts (element partition file used by this project)
    * bzmeshinfo.txt.npart.nparts (node partition file, not used by this project)
* **To run:**
    Run `mpmetis` in the case directory after the spline stage has generated
    `bzmeshinfo.txt`:
    
   ` >> mpmetis <meshfile> process_num` 
     
   `process_num` is the number of parts into which the mesh will be
   partitioned. It must match both the value passed to `mpiexec -np` and the
   second argument passed to `nsvms` or `transport`.
    
    Example:
    
    ` >> cd ../example/bifurcation/`

    ` >> mpmetis bzmeshinfo.txt 28`

    This creates `bzmeshinfo.txt.epart.28`, which must remain in the case
    directory when running either solver with 28 MPI processes. Generated
    partition files are intentionally not committed to this repository.
        
### 4. nsvms_src (C++)

* **Description:** this code is used to derive velocity field by solving incompressible steady-state Navier-Stokes equation. The code is paralleled using MPI to accelerate the computation.
                
* **Input:**
    * controlmesh.vtk  (control mesh file)
    * bzmeshinfo.txt.epart.nparts (mesh partition file)
    * bzpt.txt & cmat.txt (Bezier extraction information)
    * initial_velocity.txt (initial velocity information)
    * simulation_parameter.txt (parameter settings for the model)
* **Output:**
    * controlmesh_VelocityPressure_0.vtk (Velocity field on control mesh for visualization)
    * final_physics_VelocityPressureBezier.vtk (Velocity field in physical domain for visualization)
    * velocityfield.txt (Velocity information for transport simulation)

* **To compile:** (requires *[PETSc 3.6.1](https://www.mcs.anl.gov/petsc/)*)

   ` >> make` 

* **To run:**

   ` >> mpiexec -np process_num ./nsvms <meshfilepath> process_num [max_nonlinear_iterations]`
   
   `process_num` is the number of processors used in simulation

   `max_nonlinear_iterations` is optional and defaults to 8. The solver checks
   the global nonlinear residual after every update, exits with an error if it
   does not converge, and writes velocity/pressure output only after convergence.


   Example:

   ` >> mpiexec -np 28 ./nsvms ../example/bifurcation/ 28 8`
        
### 5. transport_src (C++)
* **Description:** this code is used to perform transport simulation and obtain concentration result.
        The code is paralleled using MPI to accelerate the computation. 

	User can define the initial condition in `UserSetting::SetInitialCondition` function in *UserSetting.cpp* and compile again to apply settings.

                
* **Input:**
    * controlmesh.vtk  (control mesh file)
    * bzmeshinfo.txt.epart.nparts (mesh partition file)
    * bzpt.txt & cmat.txt (Bezier extraction information)
    * velocity.txt (velocity field information)
    * simulation_parameter.txt (parameter settings for the model)
* **Output:**
    * controlmesh_allparticle_\*.vtk (Concentration for visualization)
    
    the output path name is set using all parameters value
            
* **To compile:** (requires *[PETSc 3.6.1](https://www.mcs.anl.gov/petsc/)*)

   ` >> make`  

* **To run:**

   ` >> mpiexec -np process_num ./transport <meshfilepath> process_num`
   
   `process_num` is the number of processors used in simulation

   Example: 

   ` >> mpiexec -np 28 ./transport ../example/bifurcation/ 28`

The solver code uses parallel computation (MPI) to accelerate computation. 
All result .vtk files are tested and can be opened in *[Paraview 5.4.0](https://www.paraview.org/)*

## Reproducible examples

Each case under `example/` contains only the small source inputs needed to
rebuild it:

* `mesh_parameter.txt`
* `simulation_parameter.txt`
* `skeleton_initial.swc`
* `skeleton_smooth.swc`

The smoothed skeleton is retained so mesh generation can be reproduced either
from the original skeleton or directly from the reviewed smoothing result.
Generated control meshes, initial velocity fields, Bezier extraction data,
METIS partitions, solver velocity fields, movies, and visualization output are
intentionally not versioned. Run the workflow above to regenerate them. In
particular, the direct solver commands require the mesh-generation, spline, and
partitioning stages to have completed first.

