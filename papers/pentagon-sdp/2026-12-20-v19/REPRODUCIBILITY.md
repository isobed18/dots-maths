# Reproducibility

Copy the files in this release to a writable directory. Verify the dated artifacts against [SHA256SUMS](SHA256SUMS), then run:

```sh
sh replay.sh
```

The replay needs Python 3, Node.js and a POSIX shell. It regenerates the entire census and all subsequent interval boxes, and rechecks the stored sparse integer multipliers in the compressed certificate file. No optimizer, random input, external database or network is used. The last line is `PASS full E12 low-bridge ordinary comparison`. Intermediate JSON files are regenerated locally.
