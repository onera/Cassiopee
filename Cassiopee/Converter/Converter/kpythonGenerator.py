#!/usr/bin/env python3
"""Build kpython: bake the prod dicts (JSON) into the bash template.

usage:
  kpythonGenerator.py kpython.in -p kpythonConfig.json \
                 [-u kpythonUserConfig.json] -o $PREFIX/bin/kpython

* developer dict (-p, required) and user dict (-u, optional); keys = prod
  names (an "_i8" suffix = int64 variant). Same name in both: user wins.
* "extends" is resolved here (a user prod may extend the devel prod of the
  same name), so the installed script is flat bash with no JSON and no
  python needed to read its configuration.
* keys / dict names starting with "_" are ignored (use them as comments).
"""
import os
import sys
import re
import json
import argparse
import subprocess

PLACEHOLDERS = {"{nthreads}": "NTHREADS", "{nprocs}": "NPROCS", "{asan_lib}": "ASAN_LIB"}
KEYS = {"launcher", "nprocs_flag", "args", "sanitize_args", "env", "extends"}
NAME_RE = re.compile(r"^[A-Za-z0-9_.+-]+$")
ENV_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_]*$")
PH_RE = re.compile("(" + "|".join(re.escape(k) for k in PLACEHOLDERS) + ")")
MARKER = "@@PROD_CONFIG@@"


def kill(msg):
    sys.exit("kpythonGenerator: " + msg)

def read(path):
    try:
        with open(path) as f: d = json.load(f)
    except (IOError, OSError, ValueError) as e:
        kill("Cannot read %s: %s." % (path, e))
    if not isinstance(d, dict):
        kill("%s must contain a JSON dict." % path)
    d = {k: v for k, v in d.items() if not k.startswith("_")}
    for name, entry in d.items():
        if not NAME_RE.match(name):
            kill("%s: invalid prod name %r." % (path, name))
        if not isinstance(entry, dict):
            kill("%s: prod '%s' must be a dict." % (path, name))
    return d

def flatten(src, name, entry, tables, seen=()):
    key = (src, name)
    if key in seen:
        kill("Circular 'extends' involving '%s'." % name)
    c = {k: v for k, v in entry.items() if not k.startswith("_")}
    base = c.pop("extends", None)
    if base is None:
        return c
    if not isinstance(base, str):
        kill("Prod '%s': 'extends' must be a string." % name)
    # a user prod may extend the devel prod of the same name
    srcs = ("devel",) if (base == name and src == "user") else ("user", "devel")
    for s in srcs:
        if base in tables[s]:
            out = flatten(s, base, tables[s][base], tables, seen + (key,))
            out.update(c)
            return out
    kill("Prod '%s' extends unknown prod '%s'." % (name, base))

def validate(name, c):
    for k in c:
        if k not in KEYS:
            sys.stderr.write("kpythonGenerator: warning: prod '%s': unknown key '%s'\n" % (name, k))
    for k in ("launcher", "nprocs_flag"):
        if k in c and not isinstance(c[k], str):
            kill("Prod '%s': '%s' must be a string." % (name, k))
    for k in ("args", "sanitize_args"):
        v = c.get(k, [])
        if not isinstance(v, list) or not all(isinstance(a, str) for a in v):
            kill("Prod '%s': '%s' must be a list of strings." % (name, k))
    env = c.get("env", {})
    if not isinstance(env, dict) or not all(
            ENV_RE.match(k) and isinstance(v, str) for k, v in env.items()):
        kill("Prod '%s': 'env' must map valid variable names to strings." % name)

def candidates(p):
    """Names to try for a prod, from most to least specific:
    sator_gcc_i8 -> sator_gcc -> sator -> default (sator_coda2 -> sator_coda)."""
    while p:
        yield p
        if p.endswith("_i8"):          # int64 variant falls back to base prod
            p = p[:-3]
            continue
        q = p.rstrip("0123456789")
        if q and q != p:
            yield q
        if "_" not in p:
            break
        p = p.rsplit("_", 1)[0]
    yield "default"

def select(prod, tables):
    """First matching (name, source); user prods are checked before devel."""
    for cand in candidates(prod):
        for src in ("user", "devel"):
            if cand in tables[src]:
                return cand, src
    kill("No entry for '%s' and no 'default' prod." % prod)

def bashWord(s):
    """Safe bash word: literal parts single-quoted, placeholders -> "$VAR"."""
    parts = []
    for tok in PH_RE.split(s):
        if not tok:
            continue
        if tok in PLACEHOLDERS:
            parts.append('"$%s"' % PLACEHOLDERS[tok])
        else:
            parts.append("'" + tok.replace("'", "'\\''") + "'")
    return "".join(parts) or "''"

def emit(c):
    """setProdConf(): straight-line bash for the one selected prod."""
    out = ["setProdConf() {",
           "    LAUNCHER=%s" % bashWord(c.get("launcher", "mpirun")),
           "    NPFLAG=%s" % bashWord(c.get("nprocs_flag", "-np")),
           "    CONF_ARGS=(%s)" % " ".join(bashWord(a) for a in c.get("args", []))]
    san = c.get("sanitize_args", [])
    if san:
        out += ['    if [ "$SANITIZE" = "1" ]; then',
                "        CONF_ARGS+=(%s)" % " ".join(bashWord(a) for a in san),
                "    fi"]
    for k, v in c.get("env", {}).items():
        out.append("    export %s=%s" % (k, bashWord(v)))
    out.append("}")
    return out

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("template")
    ap.add_argument("-p", "--prods", required=True, help="developer prods JSON.")
    ap.add_argument("-u", "--user-prods", help="optional user prods JSON.")
    ap.add_argument("-o", "--output", required=True)
    a = ap.parse_args()

    elsaprod = os.environ.get("ELSAPROD")
    if elsaprod is None:
        kill("No target prod: set ELSAPROD or use -e")

    tables = {
        "devel": read(a.prods),
        "user": read(a.user_prods) if os.access(a.user_prods, os.R_OK) else {}
    }
    name, src = select(elsaprod, tables)
    c = flatten(src, name, tables[src][name], tables)
    validate(name, c)

    srcs = [a.prods] + ([a.user_prods] if a.user_prods else [])
    lines = ["# ---- BEGIN GENERATED by kpythonGenerator.py: do not edit ----",
             "# sources: " + ", ".join(srcs),
             "# built for ELSAPROD=%s -> prod '%s' (%s)" % (elsaprod, name, src)]
    lines += emit(c)
    lines += ["# ---- END GENERATED ----"]

    with open(a.template) as f:
        tpl = f.read()
    if MARKER not in tpl:
        kill("Marker %s not found in %s." % (MARKER, a.template))
    text = tpl.replace(MARKER, "\n".join(lines), 1)

    if a.output == "-":
        sys.stdout.write(text)
        return
    with open(a.output, "w") as f:
        f.write(text)
    os.chmod(a.output, 0o755)
    try:
        if subprocess.call(["bash", "-n", a.output]) != 0:
            kill("Generated script has a syntax error.")
    except OSError:
        pass
        print("kpythonGenerator: %s written for ELSAPROD=%s (prod '%s' from %s prods)."
              % (a.output, elsaprod, name, src))


if __name__ == "__main__":
    main()
