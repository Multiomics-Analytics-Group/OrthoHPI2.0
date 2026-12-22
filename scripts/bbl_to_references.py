"""Renders paper/paper.bbl as the reference list the PDF shows.

Writes paper/references.txt (plain text) and paper/references.html (journal
names italic), one reference per paragraph, for pasting into a document.
"""
import os
import re
import sys

ACCENTS = {
    "'a": "á", "'e": "é", "'i": "í", "'o": "ó", "'u": "ú", "'c": "ć", "'n": "ń",
    "'s": "ś", "'y": "ý", "'A": "Á", "'E": "É", "'I": "Í", "'O": "Ó", "'U": "Ú",
    '"a': "ä", '"e': "ë", '"i': "ï", '"o': "ö", '"u': "ü", '"y': "ÿ",
    '"A': "Ä", '"O': "Ö", '"U': "Ü",
    "`a": "à", "`e": "è", "`i": "ì", "`o": "ò", "`u": "ù",
    "^a": "â", "^e": "ê", "^i": "î", "^o": "ô", "^u": "û",
    "~a": "ã", "~n": "ñ", "~o": "õ", "~N": "Ñ",
    "=a": "ā", "=e": "ē", "=i": "ī", "=o": "ō", "=u": "ū",
    "v s": "š", "v S": "Š", "v z": "ž", "v Z": "Ž", "v c": "č", "v C": "Č",
    "v r": "ř", "v e": "ě", "v n": "ň", "v d": "ď", "v t": "ť",
    "c c": "ç", "c C": "Ç", "c s": "ş", "c S": "Ş", "c t": "ţ",
    "u g": "ğ", "u G": "Ğ", "u a": "ă",
    ". I": "İ", ".z": "ż", ".Z": "Ż", "H o": "ő", "H u": "ű",
}
SIMPLE = {"o": "ø", "O": "Ø", "l": "ł", "L": "Ł", "i": "ı", "j": "ȷ",
          "aa": "å", "AA": "Å", "ae": "æ", "AE": "Æ", "ss": "ß"}
MATH = {"\\beta": "β", "\\alpha": "α", "\\gamma": "γ", "\\delta": "δ",
        "\\mu": "μ", "\\sim": "~", "\\times": "×"}


def unwrap(text, command, keep):
    '''Replaces \\command{a}{b}... with the argument at index `keep`.'''
    out, i = [], 0
    token = "\\" + command
    while True:
        j = text.find(token, i)
        if j < 0:
            out.append(text[i:])
            return "".join(out)
        out.append(text[i:j])
        k, args = j + len(token), []
        while k < len(text) and text[k] == "{":
            depth, start = 0, k
            while k < len(text):
                if text[k] == "{":
                    depth += 1
                elif text[k] == "}":
                    depth -= 1
                    if depth == 0:
                        k += 1
                        break
                k += 1
            args.append(text[start + 1:k - 1])
        out.append(args[keep] if len(args) > keep else "")
        i = k


def accents(text):
    def repl(m):
        body = " ".join(m.group(1).split()).replace("{", "").replace("}", "")
        for key in (body, body[0] + " " + body[1:] if body else ""):
            if key in ACCENTS:
                return ACCENTS[key]
        if body in SIMPLE:
            return SIMPLE[body]
        return ACCENTS.get(body[0] + body[-1], body[-1]) if body else ""

    text = re.sub(r"\{\\([^{}]*(?:\{[^{}]*\})?[^{}]*)\}", repl, text)
    text = re.sub(r"\\([\"'`^~=.])\{?(\w)\}?",
                  lambda m: ACCENTS.get(m.group(1) + m.group(2), m.group(2)), text)
    text = re.sub(r"\\([vcuH])\s*\{?(\w)\}?",
                  lambda m: ACCENTS.get(m.group(1) + " " + m.group(2), m.group(2)), text)
    return text


def clean(text, emph):
    text = unwrap(text, "bibinfo", 1)
    text = unwrap(text, "href", 1)
    text = unwrap(text, "path", 0)
    text = unwrap(text, "url", 0)
    text = unwrap(text, "doi", 0)
    text = text.replace("\\DOIprefix", "doi:").replace("\\URLprefix", "URL: ")
    text = text.replace("\\ArXivprefix", "arXiv:").replace("\\Pubmedprefix", "pmid:")
    text = re.sub(r"\\natexlab\{(\w)\}", r"\1", text)
    text = re.sub(r"\\penalty0\s*", "", text)
    for tex, uni in MATH.items():
        text = text.replace(tex, uni)
    text = re.sub(r"\$([^$]*)\$", r"\1", text)
    if emph == "html":
        text = re.sub(r"\{\\em\s+([^{}]*)\}", r"<i>\1</i>", text)
        text = re.sub(r"\\(?:emph|textit)\{([^{}]*)\}", r"<i>\1</i>", text)
    else:
        text = re.sub(r"\{\\em\s+([^{}]*)\}", r"\1", text)
        text = re.sub(r"\\(?:emph|textit|textbf)\{([^{}]*)\}", r"\1", text)
    text = accents(text)
    text = text.replace("~", "\u00a0").replace("\\,", "\u2009")
    text = text.replace("---", "\u2014").replace("--", "\u2013")
    text = text.replace("``", "\u201c").replace("''", "\u201d")
    text = re.sub(r"\\[a-zA-Z]+\s*", "", text)
    text = text.replace("{", "").replace("}", "")
    text = re.sub(r"[ \t\n]+", " ", text).strip()
    return text.replace(" ,", ",").replace(" .", ".").replace("( ", "(")


def entries(bbl, emph):
    chunks = bbl.split("\\bibitem")[1:]
    out = []
    for chunk in chunks:
        chunk = chunk.split("\\end{thebibliography}")[0]
        chunk = re.sub(r"^\s*\[.*?\]\s*\{[^}]*\}", "", chunk, flags=re.S)
        chunk = re.sub(r"(?m)^%.*$", "", chunk)
        parts = [clean(p, emph) for p in chunk.split("\\newblock")]
        out.append(" ".join(p for p in parts if p))
    return out


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    bbl = os.path.join(here, "paper", "paper.bbl")
    if not os.path.exists(bbl):
        raise SystemExit("no paper/paper.bbl -- build it with "
                         "`tectonic --keep-intermediates paper.tex` in paper/")
    text = open(bbl).read()

    plain = entries(text, "plain")
    with open(os.path.join(here, "paper", "references.txt"), "w") as f:
        f.write("OrthoHPI 2.0 -- reference list "
                "(%d references, as rendered in paper.pdf)\n\n" % len(plain))
        f.write("\n\n".join(plain) + "\n")

    rich = entries(text, "html")
    with open(os.path.join(here, "paper", "references.html"), "w") as f:
        f.write('<!DOCTYPE html>\n<html><head><meta charset="utf-8">'
                "<title>OrthoHPI 2.0 references</title></head><body>\n")
        f.write("<p><b>OrthoHPI 2.0 &mdash; reference list "
                "(%d references)</b></p>\n" % len(rich))
        for entry in rich:
            f.write("<p>%s</p>\n" % entry)
        f.write("</body></html>\n")

    print("%d references written to paper/references.{txt,html}" % len(plain))


if __name__ == "__main__":
    main()
