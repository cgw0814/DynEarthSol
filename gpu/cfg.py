"""Small helpers for DynEarthSol .cfg files."""
import os
import re


def get(text, section, key):
    """The value of section.key as text, or None if the file does not set it."""
    now, value = None, None
    for line in text.splitlines():
        line = line.split("#")[0].strip()
        if m := re.fullmatch(r"\[(\w+)\]", line):
            now = m.group(1)
        elif m := re.fullmatch(r"([\w.]+)\s*=\s*(.*)", line):
            if (now == section and m.group(1) == key) or m.group(1) == f"{section}.{key}":
                value = m.group(2).strip()
    return value


def put(text, section, key, value):
    """Set section.key = value, replacing the old line or adding a new one."""
    out, now, done = [], None, False
    for line in text.splitlines():
        bare = line.split("#")[0].strip()
        if m := re.fullmatch(r"\[(\w+)\]", bare):
            now = m.group(1)
            out.append(line)
            if now == section and not done:
                out.append(f"{key} = {value}")
                done = True
            continue
        if now == section and re.match(rf"{key}\s*=", bare):
            continue
        out.append(line)
    if not done:
        out += [f"[{section}]", f"{key} = {value}"]
    return "\n".join(out) + "\n"


def absolute_paths(text, folder):
    """Make file names in the model absolute, so that it can run in another folder."""
    for key in ("poly_filename", "exofilename"):
        v = get(text, "mesh", key)
        if v and not os.path.isabs(v):
            text = put(text, "mesh", key, os.path.join(folder, v))
    return text
