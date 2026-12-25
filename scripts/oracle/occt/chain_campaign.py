#!/usr/bin/env python3
"""Run operation-chain recipes on both kernels and classify every step.

Drives the facade runner (`chain_runner`, an example of `kernel-lifecycle`)
and the OpenCascade evaluator (`chain_reference.py`) line by line, so that
after a step either side refuses both continue from the last state they
agree on. Writes one row per step to ROWS:

    recipe step kind class label keep k_solids k_volume k_area o_solids
           o_volume o_area k_faces o_faces embedding crossing at_once detail

`keep` is 1 when the step advanced the chain. Classes:

    agree        same lump count, volume and area within TOLERANCE relative
                 (see `compare`), centroid within TOLERANCE times ten of the
                 size; Fast check, mesh, and both re-reads of the STEP file
                 consistent. `label` is `contact` when OpenCascade agrees
                 only with a fuzzy tolerance of 1e-7
    refused      the kernel refused what OpenCascade built (`label`: why)
    unselected   the kernel side could not resolve the selection
    occt         the kernel committed, OpenCascade has no reference: it
                 failed, defines none, or its result is suspect (`label`)
    both         neither built the step
    expected     a `refuse` step was refused
    pending      a `pending` step was refused, `learned` when it now agrees
    WRONG        `label` says how: `measure`, `lumps`, `centroid`, `fast`,
                 `mesh`, `reread` (the kernel's own), `occt-reread`,
                 `unreadable` (the kernel refuses its own STEP file),
                 `crossing` (the kernel's certified embedding check and
                 OpenCascade's self-interference check on its STEP file both
                 find faces meeting away from shared edges), `embedding`
                 (only the first does), `crossing?` (only the second),
                 `at-once` (a pattern differs from all its tools in one
                 operation), `accepted` (a `refuse` step), `panic`, `timeout`,
                 `crash`

A Boolean whose measures differ is settled by point membership: when the
estimate contradicts OpenCascade and not the kernel the row is `occt` with
label `suspect:membership`. Rows labelled `measure?` could not be settled
(no estimate, or one too coarse) and need a look.

    ulimit -v 12000000; python3 chain_campaign.py RECIPES ROWS
        --runner target/release/examples/chain_runner --occt OCCT_PYTHON
        --work DIRECTORY [--timeout SECONDS] [--cache DIRECTORY]
    python3 chain_campaign.py --summary ROWS...

`--cache` keeps OpenCascade's answers for the next run (`chain_cache.py`).

With `--minimize CLASS`, ROWS is read instead, and for each of its rows of
that class the shortest recipe that still ends in it is printed. For the
committed fixture, `--choose COUNT` prints recipes of a finished campaign that
are nowhere wrong and stay within `--max-faces`, and `--pin` writes the
reference table of a recipe file to ROWS.
"""

from __future__ import annotations

import argparse
import collections
import math
import os
import re
import select
import subprocess
import sys
import time

import chain_cache

TOLERANCE = 1.0e-7
CONTACT = 1.0e-8
# OpenCascade's reading of files with these entities was measured to be off
# by up to 1e-6 relative on solids both kernels agree on to 1e-10.
REREAD = 1.0e-5
CURVED = ("ELLIPSE", "CONICAL_SURFACE", "SPHERICAL_SURFACE", "TOROIDAL_SURFACE")
# Release seconds above which `--thin` leaves a generated recipe out.
SLOW = 0.06
BOOLEANS = ("unite", "subtract", "intersect", "linear", "circular", "mirror", "tools")
HEADER = (
    "recipe\tstep\tkind\tclass\tlabel\tkeep\tk_solids\tk_volume\tk_area\to_solids"
    "\to_volume\to_area\tk_faces\to_faces\tembedding\tcrossing\tat_once\tdetail"
)


class Lost(Exception):
    """A child died or ran out of time."""


class Child:
    """A line-by-line child process that can be killed and restarted."""

    def __init__(self, command, timeout):
        self.command, self.timeout, self.kept = command, timeout, []
        self.name = ""
        self.start()

    def start(self):
        self.process = subprocess.Popen(
            self.command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL
        )
        self.buffer = b""

    def send(self, line):
        try:
            self.process.stdin.write((line + "\n").encode())
            self.process.stdin.flush()
        except BrokenPipeError:
            pass

    def answer(self):
        deadline = time.monotonic() + self.timeout
        while b"\n" not in self.buffer:
            ready, _, _ = select.select([self.process.stdout], [], [], max(0.0, deadline - time.monotonic()))
            if not ready:
                raise Lost("timeout")
            chunk = os.read(self.process.stdout.fileno(), 1 << 16)
            if not chunk:
                raise Lost("crash")
            self.buffer += chunk
        line, _, self.buffer = self.buffer.partition(b"\n")
        return line.decode().split("\t")

    def recipe(self, name):
        self.name, self.kept = name, []
        self.send(f"recipe {name}")

    def ask(self, line):
        self.send(line)
        return self.answer()

    def recover(self):
        """Restart and replay the kept steps."""
        self.process.kill()
        self.process.wait()
        self.start()
        self.send(f"recipe {self.name}")
        for line in self.kept:
            self.ask(line)

    def settle(self, line, advanced, keep):
        """The last step is accepted, or taken back."""
        if keep:
            self.kept.append(line)
        elif advanced:
            self.send("undo")

    def close(self):
        self.process.stdin.close()
        self.process.wait()


def close(a, b, relative=TOLERANCE):
    return abs(a - b) <= relative * abs(b)


def ask(child, line):
    """(row, None) or (None, how the child was lost)."""
    try:
        return child.ask(line), None
    except Lost as lost:
        child.recover()
        return None, str(lost)


def self_checks(kernel, k, occt, step_path):
    """The kernel's result against its own exports; (label, detail) or None."""
    volume, area = float(k[7]), float(k[8])
    if k[15] != "ok":
        return "fast", k[15]
    if k[16].startswith("WRONG"):
        return "mesh", k[16]
    if k[17].startswith("WRONG"):
        return "reread", k[17]
    if k[17].startswith("refused:import"):
        return "unreadable", k[17]
    if k[19].startswith("WRONG"):
        return "at-once", k[19]
    if not os.path.exists(step_path):
        return None
    read, lost = ask(occt, f"read {step_path}")
    if lost:
        return None
    if len(read) < 5 or read[2] != "true":
        return "occt-reread", " ".join(read)
    # The reader rebuilds the trimming curves of curved faces approximately.
    with open(step_path, encoding="utf-8") as handle:
        text = handle.read()
    curved = any(f"{name}(" in text for name in CURVED)
    relative = REREAD if curved else TOLERANCE
    same = close(float(read[3]), volume, relative) and close(float(read[4]), area, relative)
    if int(read[1]) != int(k[6]) or not same:
        return "occt-reread", " ".join(read)
    k[21] = read[5]
    violated, crossing = k[18].startswith("violated"), read[5] == "crossing"
    if violated and crossing:
        return "crossing", k[18]
    if violated:
        return "embedding", k[18]
    if crossing:
        return "crossing?", f"embedding {k[18]}"
    return None


def compare(k, o):
    """How two committed results differ, or None.

    Both kernels treat features closer than an absolute tolerance as one
    (the engine up to 1e-8), so a face may lie that far from its nominal
    place: the volume may differ by the area times CONTACT, the area by a
    generous edge length times CONTACT. For a part 100 units across this is
    far below TOLERANCE; it matters for parts of a tenth of a unit.
    """
    if k[6] != o[6]:
        return "lumps"
    volume, area = float(o[7]), float(o[8])
    if abs(float(k[7]) - volume) > TOLERANCE * volume + CONTACT * area:
        return "measure"
    if abs(float(k[8]) - area) > TOLERANCE * area + CONTACT * 10.0 * math.sqrt(area):
        return "measure"
    reach = 10.0 * TOLERANCE * math.sqrt(area) + 10.0 * CONTACT
    if any(abs(float(a) - float(b)) > reach for a, b in zip(k[9:12], o[9:12])):
        return "centroid"
    return None


def classify(kernel, occt, name, index, line, work):
    """(class, label, keep, kernel row, OpenCascade row, detail)."""
    step_path = os.path.join(work, f"{name}.{index}.step")
    k, k_lost = ask(kernel, line)
    o, o_lost = ask(occt, line)
    if o is None:
        o = [name, str(index), "", "failed", o_lost, "0", "0", *["nan"] * 5, "0", "0", "0", "0"]
    if k is None:
        return "WRONG", k_lost, False, None, o, f"occt {o[3]}"
    k.append("-")  # OpenCascade's own crossing check, once it has read the file
    committed, built = k[3] == "committed", o[3] == "ok"
    detail = k[20]
    if k[3] == "panic":
        return "WRONG", "panic", False, k, o, detail
    if line.startswith("refuse"):
        if committed:
            return "WRONG", "accepted", False, k, o, f"occt {o[3]}:{o[4]}"
        return "expected", k[4], False, k, o, detail
    if line.startswith("pending") and not committed and built:
        return "pending", k[4], False, k, o, detail
    if committed:
        found = self_checks(kernel, k, occt, step_path)
        if found:
            return "WRONG", found[0], False, k, o, found[1]
        if not built:
            return "occt", f"{o[3]}:{o[4]}", False, k, o, "-"
        how, tier = compare(k, o), "-"
        if how is not None and k[2] in BOOLEANS:
            again, lost = ask(occt, "fuzzy")
            if lost:
                occt.ask(line)
            elif again[3] != "ok":
                return "occt", "suspect:fuzzy", False, k, again, f"exact volume {o[7]} area {o[8]}"
            elif compare(k, again) is None:
                how, tier, o = None, "contact", again
        if how is None:
            notes = [f"{what}={k[i]}" for what, i in (("mesh", 16), ("step", 17)) if k[i] != "ok"]
            if line.startswith("pending"):
                return "learned", tier, True, k, o, "drop the `pending`"
            return "agree", tier, True, k, o, " ".join(notes) or "-"
        if how == "measure" and k[2] in BOOLEANS:
            answer, lost = ask(occt, "estimate")
            if not lost and answer[1] != "nan":
                value, sigma = float(answer[1]), float(answer[2])
                off = [abs(float(row[7]) - value) > 5.0 * sigma for row in (k, o)]
                note = f"membership {value!r} sigma {sigma!r}"
                if off == [False, True]:
                    return "occt", "suspect:membership", False, k, o, note
                return "WRONG", "measure" if off == [True, False] else "measure?", False, k, o, note
        return "WRONG", f"{how}?" if how == "measure" else how, False, k, o, f"selected {k[5]} vs {o[5]}"
    why = k[4]
    if not built:
        return "both", f"{why}|{o[3]}:{o[4]}", False, k, o, detail
    return ("unselected" if k[3] == "unselected" else "refused"), why, False, k, o, detail


def settle(child, line, row, advanced_word, keep):
    """Bring a child to the agreed state after a step."""
    child.settle(line, row is not None and row[3] == advanced_word and not line.startswith("refuse"), keep)


def recipes(path):
    name, lines = None, []
    with open(path, encoding="utf-8") as handle:
        for raw in handle:
            line = raw.split("#", 1)[0].strip()
            if line.startswith("recipe "):
                name, lines = line.split()[1], []
            elif line == "end":
                yield name, lines
            elif line:
                lines.append(line)


def children(arguments):
    os.makedirs(arguments.work, exist_ok=True)
    kernel = Child([arguments.runner, "-", f"--step-dir={arguments.work}"], arguments.timeout)
    here = os.path.dirname(os.path.abspath(__file__))
    occt = Child([arguments.occt, os.path.join(here, "chain_reference.py"), "-"], 2.0 * arguments.timeout)
    if arguments.cache:
        occt = chain_cache.Cached(occt, arguments.cache, os.path.basename(arguments.rows))
    return kernel, occt


def run(arguments):
    kernel, occt = children(arguments)
    with open(arguments.rows, "w", encoding="utf-8") as out:
        print(HEADER, file=out)
        for name, lines in recipes(arguments.recipes):
            kernel.recipe(name)
            occt.recipe(name)
            for index, line in enumerate(lines):
                started = time.monotonic()
                verdict, label, keep, k, o, detail = classify(kernel, occt, name, index, line, arguments.work)
                settle(kernel, line, k, "committed", keep)
                settle(occt, line, o, "ok", keep)
                # A recovered child has replayed only the kept steps, so its
                # step counter, and with it the file name, restarts.
                k = k or ["-"] * 22
                kind = line.removeprefix("refuse ").removeprefix("pending ").split()[0]
                print(
                    f"{name}\t{index}\t{kind}\t{verdict}\t{label}\t{int(keep)}\t{k[6]}\t{k[7]}\t{k[8]}"
                    f"\t{o[6]}\t{o[7]}\t{o[8]}\t{k[12]}\t{o[12]}\t{k[18]}\t{k[21]}\t{k[19]}\t{detail}",
                    file=out,
                    flush=True,
                )
                elapsed = time.monotonic() - started
                if elapsed > 5.0:
                    print(f"slow {name} {index} {kind} {elapsed:.1f}s", file=sys.stderr, flush=True)
                for entry in os.listdir(arguments.work):
                    if entry.endswith(".step"):
                        path = os.path.join(arguments.work, entry)
                        if verdict == "WRONG" and "reread" in label:
                            os.replace(path, path.removesuffix(".step") + ".wrong.stp")
                        else:
                            os.remove(path)
                if index == 0 and not keep:
                    break
    kernel.close()
    occt.close()


def trial(kernel, occt, name, lines, work):
    """(class, label, detail) of the last of `lines`."""
    kernel.recipe(name)
    occt.recipe(name)
    result = None
    for index, line in enumerate(lines):
        verdict, label, keep, k, o, detail = classify(kernel, occt, name, index, line, work)
        settle(kernel, line, k, "committed", keep)
        settle(occt, line, o, "ok", keep)
        result = (verdict, label, k and k[6:9], o[6:9], detail)
        if index == 0 and not keep and len(lines) > 1:
            return None
    return result


def pin(arguments):
    """Write the reference table of a fixture's recipes to ROWS."""
    kernel, occt = children(arguments)
    with open(arguments.rows, "w", encoding="utf-8") as out:
        print("recipe\tstep\tkeep\tstatus\tsolids\tvolume\tarea\tcx\tcy\tcz\tclass", file=out)
        for name, lines in recipes(arguments.recipes):
            kernel.recipe(name)
            occt.recipe(name)
            for index, line in enumerate(lines):
                verdict, label, keep, k, o, _ = classify(kernel, occt, name, index, line, arguments.work)
                settle(kernel, line, k, "committed", keep)
                settle(occt, line, o, "ok", keep)
                usable = o[3] == "ok" and verdict != "occt" and not line.startswith("refuse")
                values = [str(o[6]), *o[7:12]] if usable else ["0", *["nan"] * 5]
                status = "ok" if usable else "none"
                print("\t".join([name, str(index), str(int(keep)), status, *values, f"{verdict} {label}"]), file=out)
    kernel.close()
    occt.close()


def choose(arguments):
    """Print up to `--choose` recipes without a WRONG step, small solids first
    come first served; ROWS is the campaign's table for RECIPES."""
    worst = collections.defaultdict(int)
    with open(arguments.rows, encoding="utf-8") as handle:
        for raw in list(handle)[1:]:
            fields = raw.rstrip("\n").split("\t")
            faces = int(fields[12]) if fields[12].isdigit() else 0
            wrong = 10**6 if fields[3] == "WRONG" else 0
            worst[fields[0]] = max(worst[fields[0]], faces, wrong)
    print("# Generated by scripts/oracle/occt/chain_recipes.py; see README.md")
    left = arguments.choose
    for name, lines in recipes(arguments.recipes):
        if left and worst[name] <= arguments.max_faces and name in worst:
            print("\n".join([f"recipe {name}", *lines, "end"]))
            left -= 1


def thin(arguments):
    """Print the recipes a short test needs; ROWS is their campaign table.

    Recipes named by hand and those with a `pending` step stay. Of the others,
    taken cheapest first (processor time of `--runner`), one stays if it takes
    less than `SLOW` seconds and a step of it has an outcome (step kind,
    class, label) that fewer than `--thin` recipes kept so far have. Order in the file does not change."""
    outcomes = collections.defaultdict(set)
    with open(arguments.rows, encoding="utf-8") as handle:
        for raw in list(handle)[1:]:
            fields = raw.rstrip("\n").split("\t")
            outcomes[fields[0]].add((fields[2], fields[3], fields[4]))
    programs = dict(recipes(arguments.recipes))
    cost = {}
    for name, lines in programs.items():
        before = os.times().children_user
        text = "\n".join([f"recipe {name}", *lines, "end", ""])
        command = [arguments.runner, "-", "--no-cross-checks"]
        subprocess.run(command, input=text, stdout=subprocess.DEVNULL, text=True, check=True)
        cost[name] = os.times().children_user - before
    fixed = {
        name
        for name, lines in programs.items()
        if not re.fullmatch(r"s\d+_.*", name) or any(line.startswith("pending ") for line in lines)
    }
    seen, kept = collections.Counter(), set()
    for name in sorted(programs, key=lambda n: (n not in fixed, cost[n], n)):
        new = cost[name] < SLOW and any(seen[outcome] < arguments.thin for outcome in outcomes[name])
        if name in fixed or new:
            kept.add(name)
            seen.update(outcomes[name])
    with open(arguments.recipes, encoding="utf-8") as handle:
        text = handle.read()
    for block in re.split(r"(?<=^end\n)", text, flags=re.MULTILINE):
        name = re.search(r"^recipe (\S+)", block, re.MULTILINE)
        if not name or name[1] in kept:
            print(block, end="")


def minimize(arguments):
    """Drop the steps before each row of a class that it does not need."""
    kernel, occt = children(arguments)
    programs = dict(recipes(arguments.recipes))
    with open(arguments.rows, encoding="utf-8") as handle:
        rows = [raw.rstrip("\n").split("\t") for raw in handle][1:]
    for row in rows:
        if row[3] != arguments.minimize:
            continue
        name, index, label = row[0], int(row[1]), row[4]
        kept = [i for i in range(index) if any(r[0] == name and r[1] == str(i) and r[5] == "1" for r in rows)]
        lines = [programs[name][i] for i in kept] + [programs[name][index]]
        found = trial(kernel, occt, name, lines, arguments.work)
        at = 1
        while at < len(lines) - 1:
            shorter = lines[:at] + lines[at + 1 :]
            result = trial(kernel, occt, name, shorter, arguments.work)
            if result and result[:2] == (row[3], label):
                lines, found = shorter, result
            else:
                at += 1
        print(f"# {found}")
        print("\n".join([f"recipe {name}.{index}", *lines, "end"]), flush=True)
    kernel.close()
    occt.close()


def summary(paths):
    classes = ["agree", "refused", "unselected", "occt", "both", "expected", "pending", "learned", "WRONG"]
    table = collections.defaultdict(collections.Counter)
    reasons = collections.defaultdict(collections.Counter)
    for path in paths:
        with open(path, encoding="utf-8") as handle:
            for raw in list(handle)[1:]:
                fields = raw.rstrip("\n").split("\t")
                table[fields[2]][fields[3]] += 1
                table["total"][fields[3]] += 1
                if fields[3] != "agree":
                    reasons[fields[3]][f"{fields[2]} {fields[4]}"] += 1
    print("kind\tsteps\t" + "\t".join(classes))
    for kind in sorted(table, key=lambda k: (k == "total", k)):
        row = table[kind]
        print(f"{kind}\t{sum(row.values())}\t" + "\t".join(str(row[c]) for c in classes))
    for name in classes[1:]:
        print(f"\n{name}")
        for reason, count in sorted(reasons[name].items(), key=lambda item: (-item[1], item[0])):
            print(f"  {count:5}  {reason}")


def main(argv):
    if "--summary" in argv:
        summary([a for a in argv[1:] if a != "--summary"])
        return 0
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("recipes")
    parser.add_argument("rows")
    parser.add_argument("--runner")
    parser.add_argument("--occt")
    parser.add_argument("--work")
    parser.add_argument("--cache", metavar="DIRECTORY")
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--minimize", metavar="CLASS")
    parser.add_argument("--pin", action="store_true")
    parser.add_argument("--choose", type=int, metavar="COUNT")
    parser.add_argument("--thin", type=int, metavar="COUNT")
    parser.add_argument("--max-faces", type=int, default=30)
    arguments = parser.parse_args(argv[1:])
    if arguments.minimize:
        minimize(arguments)
    elif arguments.pin:
        pin(arguments)
    elif arguments.choose:
        choose(arguments)
    elif arguments.thin:
        thin(arguments)
    else:
        run(arguments)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
