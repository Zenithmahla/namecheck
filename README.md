# NameCheck

NameCheck draws a molecule and asks for its IUPAC name. If the name is wrong, it says which naming rule was broken and lets the student try again. If the name describes a different molecule, it draws both.

**[Try it](https://zenithmahla.github.io/namecheck/)** · [Watch the demo](https://zenithmahla.github.io/namecheck/demo.mp4)

Open `index.html` in a browser to use it. There is nothing to install.

## What it covers

Open chains with single bonds, carrying F, Cl, Br, I and OH groups. It does not cover rings, multiple bonds, other functional groups, or R and S labels.

## How it works

1. The typed name is read into a graph of atoms and bonds.
2. The graph is compared with the molecule in the question.
3. If they match, every carbon chain is numbered from each end and ranked by the IUPAC rules to find the preferred name.
4. The first rule that was broken becomes the feedback.

Marking follows fixed rules. No AI model is used when the page runs, and nothing typed leaves the browser.

## Files

| File | Purpose |
| --- | --- |
| `index.html` | The finished page, built from the two files below |
| `engine.js` | Naming, reading, comparing and drawing |
| `ui.html` | The page's layout and controls |
| `build.py` | Puts `engine.js` into `ui.html` to make `index.html` |
| `test.js` | Tests, including 26 known mistakes |
| `verify.py` | Compares names with OPSIN and RDKit |
| `slides.pdf` | A short presentation about the project |
| `demo.mp4` | A 69-second demo with captions |

## Tests

```
for s in alkane halo alcohol mix; do node test.js $s; done
pip install rdkit py2opsin   # py2opsin also needs Java
python3 verify.py
```

Of 39,534 names compared, 39,343 matched. The other 191 were names on a one-carbon parent, such as butylchloromethylmethane, which can be read in more than one way. NameCheck never gives a name of that kind as the answer to a question.

It has not been tested with students yet.

## Credits

Made by Zenith Mahla, with code and tests written by Claude, Anthropic's AI assistant. [OPSIN](https://github.com/dan2097/opsin) and [RDKit](https://www.rdkit.org) are used only for testing.
