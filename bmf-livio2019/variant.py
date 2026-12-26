"""Write a copy of a model file with some settings changed: variant.py in.cfg out.cfg section.key=value ..."""
import os
import sys


def main():
    source, out, *changes = sys.argv[1:]
    new = {}
    for change in changes:
        name, value = change.split("=", 1)
        new[tuple(name.split(".", 1))] = value      # (section, key): value

    section, lines, done = None, [], set()

    def add_missing_keys():
        """At the end of a section, the keys that the model did not have there."""
        for name, value in new.items():
            if name[0] == section and name not in done:
                lines.append(f"{name[1]} = {value}\n")
                done.add(name)

    for line in open(source):
        text = line.strip()
        if text.startswith("["):
            add_missing_keys()
            section = text[1:text.index("]")]
        name = (section, text.split("=")[0].strip())
        if name in new and "=" in text:
            line = f"{name[1]} = {new[name]}\n"
            done.add(name)
        lines.append(line)
    add_missing_keys()
    if set(new) - done:
        sys.exit(f"no such section: {set(new) - done}")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w") as f:
        f.writelines(lines)


if __name__ == "__main__":
    main()
