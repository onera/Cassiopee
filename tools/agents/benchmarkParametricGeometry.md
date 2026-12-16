# Benchmark for generating parametric geometries

## 1.1 parametric two circles

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric geometry of two circles.
Choose the parameters to have about 3 parameters and that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/circles.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small | ❌ | | | |
| semia-large | ✅ | | | |
| glm4.7-flash-30b | ✅ | | | Took 4 min |
| gemma4-9b | ✅ | | | |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 133.1k | 11/12/26 | |

## 1.2 parametric 2D rocket

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric sketch of a rocket.
Choose the parameters to have about 5 parameters and that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/rocket.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small | ❌ | | | |
| semia-large | ✅ | | | |
| glm4.7-flash | ❌ | | | |
| gemma4-26b | ❌ | | | |
| qwen4-35b | ✅ | | | |
| nemotron-3.5-super-vl | ✅ | 141.0k | 11/12/26 | |

## 1.3 parametric 2D Letter C

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates a 2D parametric geometry 
of the letter "C".
Choose the parameters to have 3 parameters and that are key parameters to the shape.
The shape must be made of a single connected and closed sketch.
Write all scripts and artifacts to directory @/tools/sandbox/letterC.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small | ❌ | | | Overflowed context, infinite loop |
| semia-large | ✅ | | | Took 5 min |
| qwen3.5 | ❌ | | | |
| gemma4-26b | ✅ | | | |
| nemotron-3.5-super-vl | ❌ | 160.8k | 11/12/26 | works but inside half-circle of the C is flipped |

## 1.4 parametric 2D pacman shape

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that create 
a 2D parametric sketch of a pacman shape.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/pacman.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small |  | | | |
| semia-large | ✅ | | | Took 4 min |
| gemma4-26b | ❌ | | | |

## 1.5 parametric 2D smiley shape

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 2D parametric sketch of a
"smiley". The shape must be done of two circles
for the eyes and one spline for the mouth and one big circle around all.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/smiley.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small |  | | | |
| semia-large | ✅ | | | Took 4 min |
| gemma4-26b | ✅ | | | |

## 1.6 parametric 2D star

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 2D parametric sketch of a
"star" with 5 branches.
Choose the parameters to have 3 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/star.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small |  | | | |
| semia-large | ❌ | | | The trigo trick |
| gemma4-26b | ❌ | | | |
| qwen4-35b | ✅ | | 14/12/2026 | |

## 1.7 parametric 2D batman logo

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 2D parametric sketch of the shape of the batman logo. 
Choose 3 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/batman.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| qwen4-35b | ✅ | | 14/12/2026 | |

## 1.8 parametric 2D batman logo from image

Read @tools/agents/AGENTS_user.md for generic instructions.
+ image tools/sandbox/batman2/logo.png.
Write a python script that creates 
a 2D parametric sketch of the shape of the batman logo you see in the image. 
Choose 3 parameters that are key parameters to the shape.
Write all script and artifacts to @/tools/sandbox/batman2.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| qwen4-35b | ✅ | | 15/12/2026 | |

## 2.1 parametric 3D two cubes

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates
a 3D parametric surface made of the union of two cubes.
Choose the parameters to have 4 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/cubes.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| semia-small |  | | | |
| semia-large | ✅ | | | Took 6 min |
| gemma4-26b | ❌ | | | |

## 2.2 parametric fuselage

Read @tools/agents/AGENTS_user.md for generic instructions.
Write a python script that creates 
a 3D parametric surface of an airplane fuselage.
The surface will be made by lofting a set of superellipses.
Choose the parameters to have 3 parameters that are key parameters to the shape.
Write all scripts and artifacts to directory @/tools/sandbox/fuselage.

| LLM Model | Result | Tokens | Date | Notes |
|:----------|:------:|-------:|:----:|:------|
| gemma4-26b | ❌ | | | Bad geometry |
