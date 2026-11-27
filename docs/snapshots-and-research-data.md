# Reusing a map release

```sh
alzh snapshot latest --pin
alzh snapshot latest --offline --path-only
alzh compare APOE TREM2 --db latest
```

The resolver reads the public map's release index, streams its gzip archive and verifies the uncompressed SHA-256. Before promoting a download, it opens SQLite, checks the indexed build date and reads the gene summary table. The JSON receipt contains a stable `sha256:<digest>` artifact ID, origin, build time, byte count, path, pin and verification time. An explicit artifact ID can be passed to `snapshot` or `compare --db`. Cached bytes are checked again on use. [Published release index](https://map.alzh.ai/api/index.json)

Snapshot files live under `$ALZH_HOME/cache/snapshots`. A shared lock serializes downloads. A failed fetch preserves the last verified object, while an explicit offline read accepts an intact cached copy. New downloads stop when the 4 GiB cache capacity is reached. Set `--max-cache-mib` or `--cache` for another capacity or location. The resolver keeps all complete versions and records which were explicitly pinned.

The current public archive URL serves the latest deployment. A previously cached artifact ID stays usable offline. Recovering a superseded release on a new machine requires an accessible copy matching its hash. An immutable remote archive for every version would enable that recovery. A local build acquires its own verified public copy only when it is published and passes a subsequent cold download.

## PGC-ALZ3 research-only X-chromosome results

```sh
alzh pgc-x X:2699600-2700100 --analysis combined --ancestry all
alzh pgc-x X:2699600-2700100 --analysis case_control --ancestry eur --offline
```

This opt-in query covers all twelve X-chromosome analyses in the authors' deposit. Choose the combined, case–control or proxy analysis and the all-ancestry, African ancestry, European ancestry or South Asian summary. Chromosome positions are one-based **GRCh37**. The map's main genetics section uses GRCh38. Convert assemblies and compare effect alleles before joining records.

On first use, the command retrieves the 50,119,596-byte X archive and checks its byte count and Zenodo checksum. The archive lives under `$ALZH_HOME/cache/research-only/pgc-alz3/23556486`. Queries preserve source values, effect allele and reported precision. The output includes attribution, the original release and member, total matches and a paginated list in source order. Change `--limit` and `--offset` for larger selections.

These data carry **CC BY-NC-SA 4.0** and the authors' conditions. The separate research reader allows local non-commercial analysis and keeps its results out of the default map database. [Data and readme](https://zenodo.org/records/23556486) · [Contributor terms](https://cncr.nl/research/summary_statistics/) · [Publication](https://doi.org/10.1038/s41586-026-11206-y)
