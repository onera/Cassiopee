# Benchmark of code activities

## 1.1 Find leaks

Read @tools/agents/AGENTS_code.md for generic instructions.
Go to @Cassiopee/Apps/Apps/Coda/Post_IBM_CODA.py and 
find C.createHook that are not matched with C.freeHook. 
Add missing C.freeHook.

LLM tested:
qwen4-35b: OK
semia-large: OK

## 1.3 optimize shaders

Read @tools/agents/AGENTS_code.md for generic instructions.
Go to @Cassiopee/CPlot/CPlot/Shaders/dof.frag.
Try to optimize the shader code.
To install shaders, use @Cassiopee/CPlot/install. 
The test is @Cassiopee/CPlot/test/displayPost.py.
After executing the test, wait for user feedback.
