# Benchmark classic pyTree user

## 1.1 Create a simple test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that creates a structured Cartesian
grid with a field 'F' initialized at the nodes and another field 'G' initialized at the cell centers.
Save the final structured pyTree in the file 'cart.cgns'.
Write all scripts and artifacts to directory @tools/sandbox/example.

LLM tested:
- GLM 5.3 (Mistral Hosted): SUCCESS (15.9k tokens)
- Mistral Large 4: SUCCESS (29.4k tokens)
- semia-small: SUCCESS
- gemma4-26b: SUCCESS
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: SUCCESS (113k tokens)

## 1.2 Change a file format

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that converts file @tools/sandbox/example/cart.cgns to binary Tecplot format (with the .plt file extension).
Write all scripts and artifacts to directory @tools/sandbox/conversion.

LLM tested:
- GLM 5.3 (Mistral Hosted): SUCCESS (24.5k tokens)
- Mistral Large 4: SUCCESS (54.1k tokens)
- gemma4-26b: SUCCESS but wrong file extension (tp)
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: BUG? (49.8k tokens), 'G' is a nodal field

## 1.3 Change a zone type

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that reads file @tools/sandbox/example/cart.cgns and converts all zones to tetra and saves the resulting file.
Write all scripts and artifacts to directory @tools/sandbox/tetra.

LLM tested:
- GLM 5.3 (Mistral Hosted): SUCCESS (20.5k tokens)
- Mistral Large 4: SUCCESS (51.2k tokens)
- gemma4-26b: SUCCESS
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: FAIL, stuck in a loop reading convertFile2PyTree and convertPyTree2File

## 1.4 Generate an iso-surface from a field

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that reads file @tools/sandbox/example/cart.cgns and 
initialize a new variable 'H' in all zones that is a function of the coordinates. 
Then, extract an iso-surface from 'H' and save the result.
Write all scripts and artifacts to directory @tools/sandbox/isosurf.

LLM tested:
- GLM 5.3 (Mistral Hosted): SUCCESS (18.3k tokens)
- Mistral Large 4: SUCCESS (50.9k tokens)
- gemma4-26b: SUCCESS but struggle with initVars
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: SUCCESS (85.4k tokens)

## 2.1 Create a two-grid test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that creates two adjacent and matching Cartesian grids. 
Then, initialize a field 'F' at the nodes and another field 'G' at the cell centers.
Then, perform a connectMatch operation to get matching 1-to-1 connectivities.
Then, add wall boundary conditions at the bottom of the two grids.
Save the final pyTree in the file 'twogrids.cgns'.
Write all scripts and artifacts to directory @tools/sandbox/match.

LLM tested:
- GLM 5.3 (Mistral Hosted): SUCCESS (18k tokens)
- Mistral Large 4: SUCCESS (34.9k tokens)
- inkling-2-mini-26b: FAIL (not enough memory)
- gemma4-26b: FAIL
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: SUCCESS (133.3k tokens)

## 2.2 Convert two grids to a single NGON grid

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads example @tools/sandbox/match/twogrids.cgns.
Convert the grids to NGON and join them to get a single grid. Check that
boundaries and fields are still here.
Write all scripts and artifacts to directory @tools/sandbox/ngon.

LLM tested:
- GLM 5.3 (Mistral Hosted): FAIL (No BCs in final tree - used C.addBC2Zone instead if C._addBC2Zone)
- Mistral Large 4: SUCCESS (54.9k tokens - used XOR.concatenate(t) instead of T.join(t). Had to retrieve the node flow solution with a hack)
- qwen4-35b: SUCCESS
- nemotron-3.5-super-vl: SUCCESS (108.1k tokens)
