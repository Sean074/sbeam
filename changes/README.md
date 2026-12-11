# changes/

One file per closed item (process standard P1 §3). The changelog is built from
these files at the release cut by `scripts/build_changelog.py` and is never
edited by hand.

**Name:** `<slug>.<type>.md`, where `<type>` is one of `added`, `changed`,
`fixed`, `removed`, `breaking`. The slug is lower case with hyphens and is the
`--slug` given to `scripts/close.sh`.

**Content:** one bullet of at most 60 words. Say what a user of the release can
now do or must now know, then the issue.

```markdown
- **Gust cases refuse a negative gust gradient** instead of solving it as a
  tail-wind case; the error names the field (#123).
```

Tier M and L closures write the same single fragment. What a reader of the code
needs today goes into `docs/10_standard` or `docs/20_theory`, not here.
