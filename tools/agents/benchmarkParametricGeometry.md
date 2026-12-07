# Benchmark for generating parametric geometries

## 1.1 parametric two circles

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric geometry of two circles.
Choose the parameters to have about 3 parameters and that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/circles.

LLM tested:
semia-small: FAIL
semia-large: SUCCESS
glm4.7-flash-30b: SUCCESS (4 min)
gemma4-9b:  SUCCESS
ripple-preview-65b: 
qwen4-35b: SUCCESS

## 1.2 parametric 2D rocket

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric sketch of a rocket.
Choose the parameters to have about 5 parameters and that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/rocket.

LLM tested:
semia-small: FAIL 
semia-large: SUCESS
glm4.7-flash: FAIL
gemma4-26b: FAIL
qwen4-35b: SUCCESS

## 1.3 parametric 2D Letter C

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric geometry 
of the letter "C".
Choose the parameters to have 3 parameters and that are key parameters to the shape.
The shape must be made of a single connected and closed sketch.
Write all scripts and artifacts to directory @/tools/sandbox/letterC.

LLM tested:
semia-small: overflow context, infinite loop, FAIL
semia-large: SUCCESS (5 minutes)
qwen3.5: FAIL
gemma4-26b: SUCCESS 

## 1.4 parametric 2D pacman shape

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that create 
a 2D parametric sketch of a pacman shape.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/pacman.

LLM tested:
semia-small: 
semia-large: SUCCESS (4 minutes)
gemma4-26b: FAIL

## 1.5 parametric 2D smiley shape

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 2D parametric sketch of a
"smiley". The shape must be done of two circles
for the eyes and one spline for the mouth and one big circle around all.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/smiley.

LLM tested:
semia-small: 
semia-large: SUCCESS (4 minutes)
gemma-26b: SUCCESS

## 1.6 parametric 2D star

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 2D parametric sketch of a
"star" with 5 branches.
Choose the parameters to have 3 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/star.

LLM tested:
semia-small: 
semia-large: FAIL (the trigo trick)
gemma4-26b: FAIL

## 2.1 parametric 3D two cubes

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates
a 3D parametric surface made of the union of two cubes.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/cubes.

LLM tested:
semia-small: 
semia-large: SUCCESS (6 minutes)
gemma4-26b: FAIL

## 2.2 parametric fuselage

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 3D parametric surface made of an airplane fuselage.
The surface will be made by lofting a set of superellipses.
Choose the parameters to have 3 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/fuselage.

LLM tested:
gemma4-26b: FAIL (bad geometry)
