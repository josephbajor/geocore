"""OpenCascade answers of earlier campaigns, so that a re-run asks only for
what is new.

An answer depends on the steps kept so far and on the step asked for (a
`read`, on the file alone), and is stored under their digest. The process is
left where it is while answers come from the store and is brought to the
right state, by replaying the kept steps, when one is missing. Timeouts and
crashes are not stored. The store does not know the reference script: delete
the directory when `chain_reference.py` or `chain_rolling.py` changes the
meaning of a step.
"""

import glob
import hashlib
import os

# Suffix of a step whose accepted result is the one with fuzzy Booleans.
FUZZY = "\0fuzzy"


def plain(line):
    return line.removeprefix("refuse ").removeprefix("pending ")


class Cached:
    """The interface of `chain_campaign.Child` over a process and a store."""

    def __init__(self, child, directory, tag):
        self.child, self.kept, self.last, self.name = child, [], None, ""
        self.index = 0
        # The steps the process has taken; None when that is not known.
        self.live = None
        self.store, self.asked, self.found = {}, 0, 0
        os.makedirs(directory, exist_ok=True)
        for path in sorted(glob.glob(os.path.join(directory, "*.rows"))):
            with open(path, encoding="utf-8") as handle:
                for raw in handle:
                    if raw.endswith("\n"):
                        key, _, answer = raw.rstrip("\n").partition("\t")
                        self.store[key] = answer.split("\t")
        self.out = open(os.path.join(directory, f"{tag}.rows"), "a", encoding="utf-8")

    def recipe(self, name):
        self.name, self.kept, self.last, self.index = name, [], None, 0

    def key(self, line):
        if line.startswith("read "):
            with open(line[5:], "rb") as handle:
                return "r" + hashlib.sha1(handle.read()).hexdigest()
        steps = list(self.kept)
        if line in ("fuzzy", "estimate"):
            steps.append(self.last)
        return hashlib.sha1("\n".join([*map(plain, steps), plain(line)]).encode()).hexdigest()

    def replay(self, steps):
        if self.live == steps:
            return
        self.live = None
        self.child.send(f"recipe {self.name}")
        for step in steps:
            line, fuzzy, _ = step.partition(FUZZY)
            self.child.ask(line)
            if fuzzy:
                self.child.ask("fuzzy")
        self.live = list(steps)

    def ask(self, line):
        """One answer; raises what the process raises."""
        self.asked += 1
        key, step = self.key(line), line not in ("fuzzy", "estimate") and not line.startswith("read ")
        answer = self.store.get(key)
        if answer is None:
            if step:
                self.replay(self.kept)
            elif not line.startswith("read "):
                self.replay([*self.kept, self.last])
            answer = self.child.ask(line)
            if step:
                answer = answer[2:]
                if answer[1] == "ok" and not line.startswith("refuse "):
                    self.live = [*self.kept, line]
            elif line == "fuzzy":
                answer = answer[2:]
                self.live = [*self.kept, self.last + FUZZY] if answer[1] == "ok" else list(self.kept)
            self.store[key] = answer
            self.out.write("\t".join([key, *answer]) + "\n")
            self.out.flush()
        else:
            self.found += 1
        if step:
            self.last, self.index = line, self.index + 1
            return [self.name, str(self.index - 1), *answer]
        if line == "fuzzy":
            if answer[1] == "ok":
                self.last += FUZZY
            return [self.name, str(self.index - 1), *answer]
        return list(answer)

    def recover(self):
        self.live = None
        self.child.process.kill()
        self.child.process.wait()
        self.child.start()

    def settle(self, _line, advanced, keep):
        """The last step is accepted, or taken back."""
        if keep:
            self.kept.append(self.last)
        elif advanced and self.live == [*self.kept, self.last]:
            self.child.send("undo")
            self.live = list(self.kept)

    def close(self):
        self.out.close()
        self.child.close()
