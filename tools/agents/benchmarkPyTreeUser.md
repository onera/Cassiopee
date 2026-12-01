# Benchmark classic pyTree user

## 1.1 create a simple test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a structured cartesian
grid with a field 'F' initialized at nodes and a field 'G' initialized at centers. 
Write all scripts and artifacts to directory @/tools/sandbox/example.

semia-small: SUCCESS
gemma4-26b: SUCCESS

## 1.2 file format conversion

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that converts file @tools/sanbox/example/example.cgns to bin teplot fomat (.plt).
Write all scripts and artifacts to directory @/tools/sandbox/conversion.

gemma4-26b: SUCCESS but wrong file extension (tp)

## 1.3 zone type conversion

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads file @tools/sanbox/example/example.cgns. Then, convert zones to tetra and save file.
Write all scripts and artifacts to directory @/tools/sandbox/tetra.

gemma4-26b: SUCCESS

## 1.4 iso-surface

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads file @tools/sanbox/example/example.cgns. Then, initialize a new variable 'H' in 
all zones that is a function of Coordinates. 
Then extract an iso-surface from 'H' and save the result.
Write all scripts and artifacts to directory @/tools/sandbox/isosurf.

gemma4-26b: SUCCESS mais un peu de galere sur initVars

## 2.1 Create a two grids test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates two structured cartesian
adjacent matching grids. 
Initialize a field 'F' at nodes and a field 'G' at centers.
Perform a connectMatch to have matching connectivities.
Add wall BC at bottom of two grids.
Write all scripts and artifacts to directory @/tools/sandbox/example2.

inkling-2-mini-26b: not enough memory
gemma4-26b: FAIL