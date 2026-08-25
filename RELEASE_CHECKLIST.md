# Release checklist

- [ ] Both authors approved public release and the MIT code license.
- [ ] `make reproduce` passes in a clean environment.
- [ ] `shasum -a 256 -c MANIFEST.sha256` passes.
- [ ] No raw or controlled-access participant-level data are included.
- [ ] No credentials, tokens, cookies, private URLs, local absolute paths, or temporary files are included.
- [ ] No editor backup files, notebook checkpoints, caches, logs, or operating-system metadata are included.
- [ ] `CITATION.cff` and `.zenodo.json` contain the approved author order, affiliations, ORCID, title, version, and license.
- [ ] The public repository URL resolves without authentication.
- [ ] The repository has been enabled in Zenodo before GitHub release `v1.0.0` is published.
- [ ] The tagged release is archived and assigned an immutable DOI.
- [ ] The Zenodo version DOI, rather than only the concept DOI, is recorded for the submitted release.
- [ ] The JID Innovations Data Availability Statement contains the repository URL, release tag, and DOI.
- [ ] Source datasets are cited in the manuscript and linked by accession.
- [ ] Both authors reconfirm the final data, code, conflict, funding, ethics, and disclosure statements.
