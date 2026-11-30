# Contributing

Bug reports, corrections, checks against the paper and extensions are welcome. Please follow the [Code of Conduct](CODE_OF_CONDUCT.md).

## Before you start

- Search the [issues](https://github.com/shreymp/swarm-parallax/issues), and open one before a large change.
- Read the [README](../README.md), then [limitations](../docs/LIMITATIONS.md). For modelling changes, read §1 of [REPRODUCTION.md](../REPRODUCTION.md), which lists the choices and when they were made.

## Development

Follow [docs/SETUP.md](../docs/SETUP.md), then run:

```bash
.venv/bin/python -m pytest -q
```

Tests that check the maths run on synthetic skies. Mark a test `@pytest.mark.paper` if it depends on the paper's numbers and the bundled orbit file.

## Rules for results

- State the seed, trial count, epochs, constellation and noise settings behind every number.
- Report disagreements with the paper and runs that failed. Don't tune a modelling choice to match a paper number. Add an alternative and report both, as the moving-reference basis does.
- Commit modelling choices **before** running the comparison they affect, in a separate commit, so the history shows the order.
- Say whether a probability is analytic or Monte Carlo. The analytic combined value is a lower bound.
- Regenerate the JSON and figures from the scripts. Don't edit them by hand.
- Don't commit the paper's PDF or LaTeX source, credentials or local file paths.

## Pull requests

Keep each one focused. Describe the problem, the change, the checks you ran and what remains uncertain. Contributions are accepted under the [MIT license](../LICENSE).

Report security problems as [SECURITY.md](SECURITY.md) describes.
