# 2026 Bridge Design Project
This repository is used to analyze the bridge design for 2026 UofT EngSci CIV102 

## File Structure
The library and classes of the `Matboard` `Beam` `Simulation`are defined in the library folder:

    lib/
       - Matboard.py	The basic class to define a matboard placement
       - Beam.py 		The class to define a Beam by a list of Matboard objects
       - Simulation.py	The class to define a simulation on a Beam object by running loadcases
       - compute.py 	The library for helper functions
       - Run.py			
	       - run() 		The function for running a simulation on a Beam
       - Vis.py
	       - vis() 		The function for 3D demonstration
	       - sec()		The function to generate the cross section diagram
	    
The design configurations are written in python, naming as `design_*.py`
Every design configuration consist of basic configurations: matboard placements, buckling dimensions and glue positions 

    longitudinal_boards = []
    buckling_dimensions = {}
    glue = []

And Simulation and Visualization functions calling at the end

    Vis.sec(beam_0,xs=[0,185,320,440])
    Vis.vis(beam_1)
    Run.run(beam_0)



    

 
