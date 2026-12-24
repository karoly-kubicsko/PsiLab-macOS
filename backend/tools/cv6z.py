#!/usr/bin/env python3
"""ΨLab 29.0: writes basis/cc-pcv6z.gbs and basis/aug-cc-pcv6z.gbs.

The Basis Set Exchange (data version 0.12) has no cc-pCV6Z and no aug-cc-pCV6Z. This script builds them from their
sources; it contains no exponent and no coefficient itself.

  Al-Ar  J. G. Hill, S. Mazumder, K. A. Peterson, J. Chem. Phys. 132, 054108 (2010), doi:10.1063/1.3308483, from the
         correlation consistent basis set repository (ccRepo, the authors' own site). Compared with PySCF's copy (if PySCF
         is installed). The set has one contracted s and one contracted p function less than cc-pV6Z, because the core
         functions already span them. (The copies in NWChem and Psi4 keep both and are therefore not used here.)
  B-Ne   valence functions: cc-pV6Z of the Basis Set Exchange (version 1, data of the ccRepo).
         Core functions (5s5p4d3f2g1h): the original EMSL Basis Set Exchange library as distributed with NWChem, file
         core_valence_functions_cc-pcv6z. It cites "B - F: A.K. Wilson and T.H. Dunning, Jr. (to be published); Ne: D. Feller
         (to be published)". These exponents were never printed in a journal; Wilson and Dunning describe the set, without
         its exponents, in the Book of Abstracts of the 18th West Coast Theoretical Chemistry Conference, LBNL-40103 (1997).
         Compared with the copy distributed with Psi4.
  aug-   aug-cc-pCV6Z = cc-pCV6Z + the diffuse functions of aug-cc-pV6Z (those that cc-pV6Z does not have), the rule that the
         files of DZ to 5Z follow exactly (checked here).

H and He are not defined, as in the smaller core-valence sets: ΨLab takes their cc-pV6Z or aug-cc-pV6Z functions.

Usage (network access; pip install basis_set_exchange==0.12):
  python3 backend/tools/cv6z.py            writes the two files
  python3 backend/tools/cv6z.py --check    builds them and compares with the files in basis/
"""
import hashlib
import html
import io
import lzma
import os
import re
import sys
import tarfile
import urllib.request

import basis_set_exchange as bse

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
BASIS_DIR = os.path.join(ROOT, "basis")
LETTERS = "SPDFGHI"
FIRST_ROW = ["B", "C", "N", "O", "F", "Ne"]
SECOND_ROW = ["Al", "Si", "P", "S", "Cl", "Ar"]
Z = {"B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Ne": 10, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17, "Ar": 18}

DEBIAN = "http://deb.debian.org/debian/pool/main/"
NWCHEM = (DEBIAN + "n/nwchem/nwchem-data_7.0.2-4_all.deb", "/core_valence_functions_cc-pcv6z",
          "00c2d83a1829d7403334d72c07bd4f84976829b72d684b9ce82f978e055b35cf")
PSI4 = (DEBIAN + "p/psi4/psi4-data_1.3.2+dfsg-5_all.deb", "/primitives/corevalence-cc-pcv6z.gbs",
        "527b771d516df1caf3b30d024e6d2d5187e9292d7c9c05489378510d76d3c617")
CCREPO = "http://www.grant-hill.group.shef.ac.uk/ccrepo/"
CCREPO_PAGES = {"Al": ("aluminium", "al"), "Si": ("silicon", "si"), "P": ("phosphorus", "p"), "S": ("sulfur", "s"),
                "Cl": ("chlorine", "cl"), "Ar": ("argon", "ar")}


def get(url):
    request = urllib.request.Request(url, headers={"User-Agent": "python-urllib"})
    return urllib.request.urlopen(request, timeout=300).read()


def file_of_package(source):
    """A file of a Debian package (an ar archive with data.tar.xz), checked by its SHA-256."""
    url, name, checksum = source
    data, pos = get(url), 8
    while pos < len(data):
        header = data[pos:pos + 60]
        size = int(header[48:58])
        if header[:16].decode().strip().startswith("data.tar.xz"):
            with tarfile.open(fileobj=io.BytesIO(lzma.decompress(data[pos + 60:pos + 60 + size]))) as t:
                member = next(m for m in t.getmembers() if m.isfile() and m.name.endswith(name))
                text = t.extractfile(member).read()
            assert hashlib.sha256(text).hexdigest() == checksum, f"{name}: another file than the one used for ΨLab"
            return text.decode("latin1")
        pos += 60 + size + (size & 1)
    raise RuntimeError(url + ": no data.tar.xz")


# A function is (l, ((exponent, coefficient), ...)) with the numbers as text.

def value(text):
    return float(text.replace("D", "E").replace("d", "e"))


def nwchem_functions(text):
    out, shell = {}, None
    for line in text.split("\n"):
        t = line.split("#")[0].split()
        if len(t) == 2 and t[0].isalpha() and t[1] in LETTERS:
            shell = []
            out.setdefault(t[0], []).append((LETTERS.index(t[1]), shell))
        elif len(t) == 2 and shell is not None and re.match(r"[0-9.+-]", t[0]):
            shell.append((t[0], t[1]))
    return {e: [(l, tuple(p)) for l, p in f] for e, f in out.items()}


def gaussian_functions(text):
    out, lines, i, element = {}, [s.strip() for s in text.split("\n")], 0, None
    lines = [s for s in lines if s and s[0] not in "!#"]
    while i < len(lines):
        t = lines[i].split()
        if lines[i].startswith("****"):
            element = None
        elif element is None:
            if len(t) == 2 and t[1] == "0":
                element = t[0].strip("-").capitalize()
                out[element] = []
        elif len(t) == 3 and t[0].upper() in LETTERS:
            n = int(t[1])
            out[element].append((LETTERS.index(t[0].upper()), tuple(tuple(lines[i + 1 + k].split()) for k in range(n))))
            i += n
        i += 1
    return out


def ccrepo_functions(element):
    page, prefix = CCREPO_PAGES[element]
    text = get(f"{CCREPO}{page}/{prefix}basis.php?basis=cc-pCV6Z&program=Gaussian").decode("latin1")
    text = html.unescape(re.sub("<[^>]+>", "", re.sub("<br ?/?>", "\n", text))).replace("\xa0", " ")
    assert "Hill" in text and "132" in text, f"{element}: another reference than expected"
    return gaussian_functions(text)[element]


def exchange_functions(name, element):
    out = []
    for shell in bse.get_basis(name, elements=[Z[element]])["elements"][str(Z[element])]["electron_shells"]:
        (l,) = shell["angular_momentum"]
        for c in shell["coefficients"]:
            out.append((l, tuple((e, x) for e, x in zip(shell["exponents"], c) if value(x) != 0.0)))
    return out


def key(function, digits=7):
    """For comparisons: numbers instead of text, without the coefficient of a single primitive."""
    l, primitives = function
    p = sorted((value(e), value(c)) for e, c in primitives if value(c) != 0.0)
    return l, tuple((e, 1.0 if len(p) == 1 else round(c, digits)) for e, c in p)


def difference(a, b, digits=7):
    """The functions of a that b does not have, one by one."""
    left = [key(f, digits) for f in b]
    out = []
    for f in a:
        k = key(f, digits)
        if k in left:
            left.remove(k)
        else:
            out.append(f)
    return out


def same(a, b, digits=7):
    return len(a) == len(b) and not difference(a, b, digits)


def primitive(f):
    return len(f[1]) == 1


def first_row(element, core, copy):
    assert same(core, copy), f"{element}: the core functions of NWChem and Psi4 differ"
    count = [sum(1 for f in core if f[0] == l) for l in range(7)]
    assert count == [5, 5, 4, 3, 2, 1, 0] and all(primitive(f) for f in core), f"{element}: {count}"
    return exchange_functions("cc-pV6Z", element) + core


def second_row(element):
    repository, valence = ccrepo_functions(element), exchange_functions("cc-pV6Z", element)
    # the ccRepo prints fewer digits of some coefficients than the Basis Set Exchange has
    core = difference(repository, valence, 6)
    left_out = difference(valence, repository, 6)
    assert all(primitive(f) for f in core) and [sum(1 for f in core if f[0] == l) for l in range(7)] == [5, 5, 5, 4, 3, 2, 1], element
    assert [(l, len(p) > 5) for l, p in left_out] == [(0, True), (1, True)], (element, left_out)
    functions = [f for f in valence if f not in left_out] + core
    assert same(functions, repository, 6), element
    try:
        from pyscf.gto import basis as pyscf_basis
        shells = pyscf_basis.load("cc-pcv6z", element)
        copy = [(s[0], tuple((repr(x[0]), repr(x[k])) for x in s[1:])) for s in shells for k in range(1, len(s[1]))]
        assert same(functions, copy, 6), f"{element}: PySCF has another set"
        print(f"  {element}: equal to PySCF's cc-pCV6Z")
    except ImportError:
        print(f"  {element}: PySCF is not installed: not compared")
    return functions


def text_of(name, functions, header):
    """The Gaussian94 text as the Basis Set Exchange writes it."""
    basis = bse.get_basis("cc-pV6Z", elements=[Z[e] for e in functions])
    for e, f in functions.items():
        basis["elements"][str(Z[e])]["electron_shells"] = [
            {"function_type": "gto" if l < 2 else "gto_spherical", "region": "", "angular_momentum": [l],
             "exponents": [x for x, _ in p], "coefficients": [[c for _, c in p]]} for l, p in f]
    basis["name"] = basis["description"] = name
    return bse.writers.write_formatted_basis_str(basis, "gaussian94", header)


def header_of(name, augmented):
    line = "-" * 70
    diffuse = ["Diffuse functions: those of aug-cc-pV6Z (Basis Set Exchange 0.12, version 1).",
               "  T. van Mourik, A. K. Wilson, T. H. Dunning, Jr., Mol. Phys. 96, 529 (1999) (B-Ne);",
               "  T. van Mourik, T. H. Dunning, Jr., Int. J. Quantum Chem. 76, 205 (2000) (Al-Ar)."] if augmented else []
    lines = [
        line, "Built by backend/tools/cv6z.py of ΨLab 29.0; the Basis Set Exchange has no " + name, line,
        "  Basis set: " + name, "       Role: orbital",
        "Al-Ar: J. G. Hill, S. Mazumder, K. A. Peterson, J. Chem. Phys. 132, 054108 (2010), from the ccRepo.",
        "B-Ne, valence functions: cc-pV6Z (Basis Set Exchange 0.12, version 1).",
        "  A. K. Wilson, T. van Mourik, T. H. Dunning, Jr., J. Mol. Struct. THEOCHEM 388, 339 (1996).",
        "B-Ne, core functions: EMSL Basis Set Exchange library, as distributed with NWChem 7.2.2 and Psi4 1.3.2.",
        "  It cites B-F: A. K. Wilson, T. H. Dunning, Jr. (to be published); Ne: D. Feller (to be published).",
        "  The exponents were not printed in a journal. Description of the set (without exponents): A. K. Wilson,",
        "  T. H. Dunning, Jr., 18th West Coast Theoretical Chemistry Conference, LBNL-40103 (1997)."] + diffuse + [line]
    return "\n".join((s if s == line else " " + s) for s in lines) + "\n"


def main():
    assert bse.version() == "0.12", "basis_set_exchange 0.12 is needed"
    # the rule for the diffuse functions, in the files of ΨLab
    for x in "dtq5":
        files = {n: gaussian_functions(open(os.path.join(BASIS_DIR, f"{n}{x}z.gbs"), encoding="utf-8").read())
                 for n in ("cc-pv", "aug-cc-pv", "cc-pcv", "aug-cc-pcv")}
        for e in FIRST_ROW + SECOND_ROW:
            diffuse = difference(files["aug-cc-pv"][e], files["cc-pv"][e])
            assert same(files["aug-cc-pcv"][e], files["cc-pcv"][e] + diffuse), (x, e)
    print("aug-cc-pCVXZ = cc-pCVXZ + diffuse functions of aug-cc-pVXZ: exact for X = D, T, Q, 5, B-Ne and Al-Ar")
    core, copy = nwchem_functions(file_of_package(NWCHEM)), gaussian_functions(file_of_package(PSI4))
    plain = {e: first_row(e, core[e], copy[e]) for e in FIRST_ROW}
    print("B-Ne: the core functions of NWChem and Psi4 are equal")
    plain.update({e: second_row(e) for e in SECOND_ROW})
    augmented = {}
    for e, f in plain.items():
        diffuse = difference(exchange_functions("aug-cc-pV6Z", e), exchange_functions("cc-pV6Z", e))
        assert sorted(l for l, _ in diffuse) == list(range(7)), e
        augmented[e] = f + diffuse
    failed = False
    for name, functions in (("cc-pCV6Z", plain), ("aug-cc-pCV6Z", augmented)):
        path = os.path.join(BASIS_DIR, name.lower() + ".gbs")
        text = text_of(name, functions, header_of(name, name.startswith("aug")))
        written = gaussian_functions(text)
        assert all(same(written[e], functions[e]) for e in functions), "the writer has changed a number"
        sizes = {e: sum(2 * l + 1 for l, _ in f) for e, f in functions.items()}
        if "--check" in sys.argv[1:]:
            equal = os.path.exists(path) and open(path, encoding="utf-8").read() == text
            failed = failed or not equal
            print(path + (": as built from the sources" if equal else ": DIFFERS from the sources"))
        else:
            with open(path, "w", encoding="utf-8") as f:
                f.write(text)
            print("written:", path, sizes)
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
