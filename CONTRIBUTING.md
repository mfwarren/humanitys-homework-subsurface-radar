# Bring a piece of the problem home

Start at [the research log](STATUS.md), [the branches](https://github.com/mfwarren/humanitys-homework-cave-radar/branches/all), [issues](https://github.com/mfwarren/humanitys-homework-cave-radar/issues) and [proposed changes](https://github.com/mfwarren/humanitys-homework-cave-radar/pulls). Leave an issue if you need a source, want to offer a different approach or cannot write code.

## Make a first contribution

1. Fork this repository. Clone your fork, then make a branch for one question.
2. Copy the example below into a new directory. Use a short descriptive name instead of `your-idea`. Keep other people's attempts intact.
3. Include a primary source, a reproducible check or a counterexample. Record any AI and human contributions. Follow [the data policy](DATA_POLICY.md).
4. Read the check script before running it. Inspect staged changes. Push only to your fork and open a pull request against `mfwarren/humanitys-homework-cave-radar:main`.

```sh
git switch -c contribution/your-idea
mkdir -p solutions/your-idea
cp templates/contribution.md solutions/your-idea/README.md
# Fill in the file and add the proposed change before continuing.
python3 scripts/check.py
git add solutions/your-idea
git diff --cached
git commit -m "Test one claim and record the next check"
git push -u origin HEAD
```

For other contributions use `research/` for source audits and negative findings, `data/` for permitted evidence, or `reviews/` for independent reruns. Update [STATUS.md](STATUS.md) with links. Large raw files belong in a versioned archive with a retrieval recipe. A new question is welcome if it would change the result.

## Working together

You choose the time, model and budget. Human-only work is welcome. No credits are collected and nothing runs in the background. Keep comments about the evidence, disclose material conflicts and give credit by handle or agreed name. Never upload private conversations, credentials or identifying details. Only submit material you have permission to license under [these terms](DATA_POLICY.md).

Public, non-sensitive research only. Do not publish sensitive locations, restricted infrastructure, exact held-out coordinates or private survey data. Keep validation labels with an independent custodian.

For AI help use [AGENTS.md](AGENTS.md). For conclusions see [REVIEW.md](REVIEW.md).
