# Benchmark of code activities

## 1.1 Find leaks

Read @tools/agents/AGENTS_code.md for generic instructions.
Go to @Cassiopee/Apps/Apps/Coda/Post_IBM_CODA.py and 
find C.createHook that are not matched with C.freeHook. 
Add missing C.freeHook.

LLM tested:
qwen4-35b: OK
semia-large: OK