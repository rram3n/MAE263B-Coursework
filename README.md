# MAE 263B Coursework

Robot kinematics and dynamics projects for UCLA MAE 263B (Dynamics of Robotic Systems), Winter 2026. Projects 2 to 4 are built around the Mitsubishi RH-3FRH5515 SCARA arm.

<p align="center">
  <img src="Project 2/matlab_files/img/traj_6D_taskspace_pick1.jpg" width="380" alt="SCARA pick-and-place trajectory">
  <img src="Project 4/matlab/part3_plots/Part3a_GoalFunction_Contour.png" width="380" alt="Link length optimization">
</p>

| Project | Topic | Work |
|---|---|---|
| [Project 2](Project%202) | Trajectory generation | Pick-and-place of chips from a feeder to four PCB corners with a Yamaha gripper. Derived the DH table and inverse kinematics, placed the feeder, PCB and via points, then generated LSPB trajectories in task space and joint space within the arm's velocity and acceleration limits and compared them in an animated MATLAB model. |
| [Project 3](Project%203) | Jacobian | Derived the SCARA Jacobian symbolically by velocity propagation, force propagation and the explicit method, checked that all three agree, verified the results graphically and analyzed the singular configurations. |
| [Project 4](Project%204) | Jacobian-based design | Plotted manipulability ellipsoids for a 2R arm, compared isotropy, condition number and manipulability across 20 link-length configurations, then optimized the link lengths to L1 = 300 mm and L2 = 210 mm, close to the RH-3FRH5515's 325 mm and 225 mm. |
| [Project 5](Project%205) | Dynamics | Derived the 2R arm's equations of motion with Newton-Euler and Lagrange, simulated a straight-line trajectory under an external end-effector load, compared joint torques with and without gravity in the motion plane, and computed the inertia tensor of a composite link. |

## Files

Each project folder has its MATLAB code (`matlab_files/`, `matlab/` or `matlab code/`) with the generated plots. Projects 2 to 4 also include the report.
