# Search embedding slots (Milestone 2)

Do **not** store raw embedding vectors inside `node.json`. Milestone 2 index builders should embed these four text slots derived from Node files:

| Slot | Source fields |
| --- | --- |
| `claim` | `abstract.headline` + `hypothesis.statement` + `abstract.verdict` |
| `gaps` | `hypothesis.knowledge_gap` + `discussion.limitations` + `discussion.open_questions` |
| `methods` | `scope` + `datasets_used` + `data/input/schema.json` columns + statistical tests from `data/output/stats.json` |
| `context` | `discussion.context` + `discussion.comparisons` |

Concatenate list fields in document order. Keep the source text in the Node; store vectors only in the Milestone 2 search index.
