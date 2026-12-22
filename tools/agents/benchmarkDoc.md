# Benchmark of doc activities

## 1.1 translate french comments

Read @tools/agents/AGENTS_doc.md for generic instructions.
Go to @Cassiopee/Generator/test and translate the french comments
that are in the python scripts to english.

LLM tested:
qwen4-35b: OK

## 1.2 check doc strings

Read @tools/agents/AGENTS_doc.md for generic instructions.
Go to @Cassiopee/Generator/Generator/PyTree.py. Check all 
function docstrings. If docstring is missing, add a short one.

LLM tested:
qwen4-35b: OK

## 1.3 check IN/OUT documentation

Read @tools/agents/AGENTS_doc.md for generic instructions.
Go to @Cassiopee/Generator/Generator/PyTree.py. Check all 
function for IN/OUT documentation. If IN/OUT documentation is missing, add one.
If it is not following the rules, correct it.

LLM tested:
qwen4-35b: OK

