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

## 1.4 propagate shader

Read @tools/agents/AGENTS_code.md for generic instructions. Propagate the shader logic of @Cassiopee/CPlot/CPlot/Shaders/anisotropic.frag and vert to isoAnisotropic.frag and vert, that must do the same thing except with field colors. To install shaders, use @Cassiopee/CPlot/install. 
The test is @/Cassiopee/CPlot/test/displayShaders3.py

## 1.5 replace DL by VBO

Read @tools/agents/AGENTS_code.md for generic instructions.
In CPlot code (@Cassiopee/CPlot/CPlot), replace
display lists with 
vertex buffer object and vertex array object. Keep the 
memory usage as low as possible. Try to minimize the number of
push to the GPU. Coordinates must be double on GPU and others (colors,
textuv, ...) should be floats.
Test with 
@Cassiopee/CPlot/test/displayOSGL_t1.py,
@Cassiopee/CPlot/test/displayPost_t1.py,
@Cassiopee/CPlot/test/displayShaders_t1.py for non regression.
