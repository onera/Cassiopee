# Benchmark classic pyTree user

## 1.1 create a simple test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a structured Cartesian
grid with a field 'F' initialized at the cell-nodes and another field 'G' initialized at the cell-centers.
Save the final structured pyTree in filename 'cart.cgns'.
Write all scripts and artifacts to directory @/tools/sandbox/example. 

LLM tested:
- semia-small: SUCCESS
- gemma4-26b: SUCCESS

## 1.2 file format conversion

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that converts file @tools/sandbox/example/cart.cgns to bin teplot format (with .plt file extension).
Write all scripts and artifacts to directory @/tools/sandbox/conversion.

LLM tested:
- gemma4-26b: SUCCESS but wrong file extension (tp)

## 1.3 zone type conversion

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads file @tools/sandbox/example/cart.cgns and convert all zones to tetra and save the file.
Write all scripts and artifacts to directory @/tools/sandbox/tetra.

LLM tested:
- gemma4-26b: SUCCESS

## 1.4 iso-surface

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads file @tools/sandbox/example/cart.cgns and 
initialize a new variable 'H' in all zones that is a function of the coordinates. 
Then, extract an iso-surface from 'H' and save the result.
Write all scripts and artifacts to directory @/tools/sandbox/isosurf.

LLM tested:
- gemma4-26b: SUCCESS mais un peu de galere sur initVars

## 2.1 Create a two grids test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates two adjacent and matching Cartesian grids. 
Then, initialize a field 'F' at the cell-nodes and another field 'G' at the cell-centers.
Then, perform a connectMatch operation to get matching 1-to-1 connectivities.
Then, add wall boundary conditions at the bottom of the two grids.
Write all scripts and artifacts to directory @/tools/sandbox/match.

LLM tested:
- inkling-2-mini-26b: FAIL (not enough memory)
- gemma4-26b: FAIL