# Benchmark classic pyTree user

## 1.1 Create a simple test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that creates a structured Cartesian
grid with a field 'F' initialized at the nodes and another field 'G' initialized at the cell centers.
Save the final structured pyTree in the file 'cart.cgns'.
Write all scripts and artifacts to directory @tools/sandbox/example.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ✅ | 15.9k | | |
| Mistral Large 4 | ✅ | 29.4k | | |
| semia-small | ✅ | | | |
| gemma4-26b | ✅ | | | |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 113k | 05/12/26 | |

## 1.2 Change a file format

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that converts file @tools/sandbox/example/cart.cgns to binary Tecplot format (with the .plt file extension).
Write all scripts and artifacts to directory @tools/sandbox/conversion.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ✅ | 24.5k | | |
| Mistral Large 4 | ✅ | 54.1k | | |
| gemma4-26b | ✅ | | | Wrong file extension (`tp`) |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ⚠️ | 49.8k | 05/12/26 | Possible bug? `G` is a nodal field |

## 1.3 Change a zone type

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that reads file @tools/sandbox/example/cart.cgns and converts all zones to tetra and saves the resulting file.
Write all scripts and artifacts to directory @tools/sandbox/tetra.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ✅ | 20.5k | | |
| Mistral Large 4 | ✅ | 51.2k | | |
| gemma4-26b | ✅ | | | |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ❌ | | 05/12/26 | Stuck in a loop reading `convertFile2PyTree` and `convertPyTree2File` |

## 1.4 Generate an iso-surface from a field

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that reads file @tools/sandbox/example/cart.cgns and 
initialize a new variable 'H' in all zones that is a function of the coordinates. 
Then, extract an iso-surface from 'H' and save the result.
Write all scripts and artifacts to directory @tools/sandbox/isosurf.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ✅ | 18.3k | | |
| Mistral Large 4 | ✅ | 50.9k | | |
| gemma4-26b | ✅ | | | Struggled with `initVars` |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 85.4k | 05/12/26 | |

## 2.1 Create a two-grid test file

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a Python script that creates two adjacent and matching Cartesian grids. 
Then, initialize a field 'F' at the nodes and another field 'G' at the cell centers.
Then, perform a connectMatch operation to get matching 1-to-1 connectivities.
Then, add wall boundary conditions at the bottom of the two grids.
Save the final pyTree in the file 'twogrids.cgns'.
Write all scripts and artifacts to directory @tools/sandbox/match.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ✅ | 18k | | |
| Mistral Large 4 | ✅ | 34.9k | | |
| inkling-2-mini-26b | ❌ | | | Not enough memory |
| gemma4-26b | ❌ | | | |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 133.3k | 05/12/26 | |

## 2.2 Convert two grids to a single NGON grid

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that reads example @tools/sandbox/match/twogrids.cgns.
Convert the grids to NGON and join them to get a single grid. Check that
boundaries and fields are still here.
Write all scripts and artifacts to directory @tools/sandbox/ngon.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| GLM 5.3 (Mistral Hosted) | ❌ | | | No BCs in final tree. Used `C.addBC2Zone` instead of `C._addBC2Zone` |
| Mistral Large 4 | ✅ | 54.9k | | Used `XOR.concatenate(t)` instead of `T.join(t)`. Had to retrieve the node flow solution with a hack |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 108.1k | 05/12/26 | |
