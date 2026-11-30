# Security policy

This is research simulation code. It opens no network service beyond a local Jupyter session. The only code that uses the network is `scripts/fetch_data.py`, which checks each download against a fixed SHA-256 hash. Only the current `main` branch is maintained.

## Reporting a vulnerability

Private vulnerability reporting is not enabled on this repository. Open an issue that says you have a security report, **without any details**, and the maintainer will arrange a private channel. Response times are not guaranteed.

## Scope and responsible use

The project simulates a published attack in order to test a defence. It produces no radio signals and contains no transmitter or receiver code. Transmitting on GNSS frequencies without authorisation is illegal in most countries. Please don't open issues asking for help doing it.
