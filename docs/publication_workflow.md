# Public release workflow

1. Run `make reproduce` in a clean Python environment.
2. Confirm `MANIFEST.sha256` with `shasum -a 256 -c MANIFEST.sha256`.
3. Review `RELEASE_CHECKLIST.md` and confirm that no restricted source data, credentials, private URLs, local paths, internal records, or editor backup files are present.
4. Initialize a Git repository on branch `main`, commit the verified package, and create an empty public GitHub repository named `vitiligo-casp7-reproducibility`.
5. Push `main` to GitHub and verify that the README, license, citation prompt, and figure previews render correctly.
6. Before publishing the first GitHub release, connect the GitHub account to Zenodo, synchronize the repository list, and enable this repository in the Zenodo GitHub integration.
7. Draft a GitHub release from tag `v1.0.0`, using `docs/release_notes_v1.0.0.md`. Review all metadata and assets, then publish the release.
8. Wait for Zenodo to ingest `v1.0.0`. Verify the creators, affiliations, ORCID, software title, version, open-access status, and MIT license before using the assigned DOI.
9. Preserve both identifiers: the version DOI for the manuscript's exact software release and the concept DOI for the software family. Use the version DOI in the submitted Data Availability statement.
10. Replace the repository and DOI placeholders in JID Innovations Author Details and update the cover letter from future tense to past tense.
11. Upload the four figure source-data tables and Supplementary Data S1 with the journal submission.

Do not rewrite or force-push the archived release. Corrections should be issued as a new tagged version with a short change record.
