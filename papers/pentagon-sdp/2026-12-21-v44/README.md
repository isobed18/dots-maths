# Two marked witness exclusions in eleven-site Gram comparison

Preprint, 21 December 2026 (release 44). At original ordinary capacity in the E13 radial link, let the terminal law omit and charge both marked A sites (0 and 9). A first witness for the genuine strongest retained 0–4 edge cannot omit and charge exactly sites 9 and 3 if its relative sign mask is 122 or 250. This excludes two marked O520 profiles. It does not close q513 or E13, and does not change the terminal or parent coverage counts.

- [Preprint PDF](manuscript.pdf) and [XeLaTeX source](manuscript.tex)
- [SHA-256 manifest](SHA256SUMS)
- Exact replay archive (download all parts): [00](replay.tar.gz.part-00), [01](replay.tar.gz.part-01), [02](replay.tar.gz.part-02), [03](replay.tar.gz.part-03), [04](replay.tar.gz.part-04), [05](replay.tar.gz.part-05), [06](replay.tar.gz.part-06), [07](replay.tar.gz.part-07).

The combined gzip is 5,430,827 bytes with SHA-256 `142c9567007fee818aa6c65cc2ac6f98b7f3d24b2533ae10fc15e4b9d4972e4f`. Use Python 3 for exact replay and Node.js additionally to regenerate the marked chart sets.

```sh
sha256sum -c SHA256SUMS
cat replay.tar.gz.part-0[0-7] > replay.tar.gz
printf '%s  %s\n' 142c9567007fee818aa6c65cc2ac6f98b7f3d24b2533ae10fc15e4b9d4972e4f replay.tar.gz | sha256sum -c -
mkdir -p replay
tar -xzf replay.tar.gz -C replay
cd replay
sha256sum -c SHA256SUMS
python3 -B -S audit.py --regenerate
sh prior-e13/replay.sh
```

The proof includes 7,858 exact refutations and 719 terminal split leaves. Of the 3,186 quarter-cap charts, 3,174 are excluded directly and 12 reduce to the already excluded strongest-F banks. The archive includes the proof supplement and its exact premise ledger. Compile the article with `xelatex manuscript.tex` twice using Latin Modern.
