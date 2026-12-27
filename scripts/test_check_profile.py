#!/usr/bin/env python3
"""Tests for check_profile_ncbi.py, on a four-taxon taxonomy written in a temporary folder.

Run: tools/env/bin/python scripts/test_check_profile.py
"""
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
RANKS = ("acellular root,cellular root,other entries|realm,domain|kingdom|phylum|class|order|family|genus|"
         "species|strain")

# taxid, parent, rank, scientific name
NODES = [("1", "1", "no rank", "root"),
         ("2", "1", "cellular root", "cellular organisms"),
         ("1239", "2", "phylum", "Bacillota"),
         ("1485", "1239", "genus", "Clostridium"),
         ("1502", "1485", "species", "Clostridium perfringens"),
         ("1488", "1485", "species", "Clostridium butyricum")]


def write_taxonomy(folder, leave_out=()):
    """An NCBI-shaped taxdump; leave_out drops taxa from names.dmp only, as a retired name does."""
    with open(os.path.join(folder, "nodes.dmp"), "w") as handle:
        for taxid, parent, rank, _ in NODES:
            handle.write(f"{taxid}\t|\t{parent}\t|\t{rank}\t|\n")
    with open(os.path.join(folder, "names.dmp"), "w") as handle:
        for taxid, _, _, name in NODES:
            if taxid in leave_out:
                continue
            handle.write(f"{taxid}\t|\t{name}\t|\t\t|\tscientific name\t|\n")
    open(os.path.join(folder, "merged.dmp"), "w").close()


def profile(sample, rows):
    head = (f"#CAMI Submission for Taxonomic Profiling\n@SampleID:{sample}\n@Version:0.9.2\n@Ranks:{RANKS}\n"
            "@@TAXID\tRANK\tTAXPATH\tTAXPATHSN\tPERCENTAGE\n")
    return head + "".join("\t".join(r) + "\n" for r in rows)


CELLULAR = ("2", "cellular root", "2", "cellular organisms", "100.0")
PHYLUM = ("1239", "phylum", "2|||1239", "cellular organisms|||Bacillota", "100.0")
GENUS = ("1485", "genus", "2|||1239||||1485", "cellular organisms|||Bacillota||||Clostridium", "100.0")
PERFRINGENS = ("1502", "species", "2|||1239||||1485|1502",
               "cellular organisms|||Bacillota||||Clostridium|Clostridium perfringens", "60.0")
BUTYRICUM = ("1488", "species", "2|||1239||||1485|1488",
             "cellular organisms|||Bacillota||||Clostridium|Clostridium butyricum", "40.0")
GOOD = [CELLULAR, PHYLUM, GENUS, PERFRINGENS, BUTYRICUM]


def run(folder, text, taxonomy, *extra):
    path = os.path.join(folder, "p.profile")
    open(path, "w").write(text)
    done = subprocess.run([sys.executable, os.path.join(HERE, "check_profile_ncbi.py"), path, taxonomy, *extra],
                          capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


def main():
    failures = []

    def expect(name, condition, output):
        print(("ok   " if condition else "FAIL ") + name)
        if not condition:
            failures.append(name)
            print("".join("      " + line + "\n" for line in output.splitlines()))

    with tempfile.TemporaryDirectory() as folder:
        taxonomy = os.path.join(folder, "tax")
        os.mkdir(taxonomy)
        write_taxonomy(taxonomy)
        retired = os.path.join(folder, "tax_retired")
        os.mkdir(retired)
        write_taxonomy(retired, leave_out={"1485"})  # genus name retired, as Mktvariviridae was

        code, out = run(folder, profile("s0", GOOD), taxonomy)
        expect("a good profile passes", code == 0 and "0 errors" in out, out)

        code, out = run(folder, profile("s0", GOOD + [PERFRINGENS]), taxonomy)
        expect("a duplicated taxon is an error", code == 1 and "duplicate taxon" in out, out)

        code, out = run(folder, profile("s0", GOOD), taxonomy, "--expect", "s", "2")
        expect("a missing sample is an error", code == 1 and "missing: ['s1']" in out, out)

        text = profile("s0", GOOD) + profile("s1", GOOD)
        code, out = run(folder, text, taxonomy, "--expect", "s", "2")
        expect("two samples satisfy --expect", code == 0, out)

        bad = ("99999", "species", "2|||1239||||1485|99999",
               "cellular organisms|||Bacillota||||Clostridium|Nonesuch bacterium", "0.0")
        code, out = run(folder, profile("s0", GOOD + [bad]), taxonomy)
        expect("a taxon missing from the taxonomy is a listed error, not a KeyError",
               code == 1 and "taxon is not in this taxonomy: 99999" in out and "Traceback" not in out, out)

        # the real failure: the row's own taxon exists, but an ancestor's name was retired
        code, out = run(folder, profile("s0", GOOD), retired)
        expect("an ancestor with no name is a listed error, not a KeyError",
               code == 1 and "no scientific name" in out and "Traceback" not in out, out)

    print(f"\n{len(failures)} of 6 failed" if failures else "\nall 6 passed")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
