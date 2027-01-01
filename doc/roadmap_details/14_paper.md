<!-- Detailed roadmap specification split from doc/roadmap.md -->

# 14. The paper {#paper}

*Admission: the written, citable account of what exists, in the form a journal and arXiv take. Nothing here adds a feature; an item that finds the library cannot support a sentence removes the sentence or names the item elsewhere in this file that would make it true. Added in November 2026. Every policy, limit and address of a third party below is quoted from memory and marked †, as in the [specification index](#specification-index): open it before relying on it, since submission rules change more often than file formats.*

**State today, for the whole section.** `paper/` holds a complete draft that builds (`make -C paper`), its generated numbers, tables and figures, the claims table, the measured share inherited from meshio and meshlane, the protocol and results of the experiments, and the checks of the text; [`paper/README.md`](https://github.com/loumalouomega/meshioplusplus/blob/master/paper/README.md) is the map. What is left needs the authors: the decisions, the runs on their machine at the version they choose, and the review and submission.

### 14.1 Decisions to take first {#paper-decisions}

The authors' decisions, not an agent's: an agent prepares the options below in `paper/DECISIONS.md` and stops there. Several are calendar-bound (consent, endorsement, a journal's turnaround), so they start before any writing. **S, calendar-bound**

- **State today.** `paper/DECISIONS.md` has an entry for each with what is known, a recommendation and a proposed text for the disclosure; no decision or consent is recorded. Its notes on third parties come from search results of 1 January 2027, since the pages could not be opened. `paper/` is out of the sdist and of the code scans.
- **14.1.1 What kind of paper.** Recommended: one full software paper (12 to 20 pages) describing design, verification and performance, posted to arXiv and submitted to one journal; and, separately and later, a short JOSS-style note if the authors want a reviewed software citation. The two are different texts: a short note cannot carry the architecture, and a long paper is not what JOSS reviews.
- **14.1.2 Venue after arXiv.** Candidates and what to check for each†: *Journal of Open Source Software* (a `paper.md` of about 250 to 1,000 words plus the repository itself under review; its scope and substantial-effort criteria; its policy on AI-assisted contributions, which has changed recently: *verify first*, since it may decide eligibility); *SoftwareX* (an original software publication of a few pages on its template, with a code metadata table); *ACM Transactions on Mathematical Software* (a full paper, optionally with a Collected Algorithms submission of the code); *Engineering with Computers*, *Advances in Engineering Software*, *Computer Physics Communications* (its program library); *SIAM Journal on Scientific Computing*'s software section. For each: length limit, template, open-access cost, preprint policy (that an arXiv posting before submission is allowed, and under which licence), review time. Recommended order to try: TOMS or SoftwareX for the full paper, JOSS for the note.
- **14.1.3 arXiv category.** Primary `cs.MS` (Mathematical Software), cross-lists `cs.CE` (Computational Engineering, Finance, and Science) and `cs.CG` (Computational Geometry), possibly `math.NA`†. A first submission to a category may need an endorsement from an established author there†: find out for the submitting account before the text is ready, since it can take days.
- **14.1.4 Authors.** The list and order; written consent of every person named, including those in `CITATION.cff` who would be authors by virtue of upstream meshio's code (its author is listed there) and anyone whose contribution arrived through the `meshlane` fork; whether upstream authors are authors of *this* paper or are cited and acknowledged, which is theirs to say; affiliations, ORCID identifiers, a corresponding author, funding and competing-interest statements. `CITATION.cff` and the paper's author list need not be equal, but the difference must be deliberate.
- **14.1.5 Disclosure of AI assistance.** A large part of this repository was written with coding agents, and the commit history says so. arXiv and each journal have a policy on generative tools (not authors; use to be stated)†: read the current text of each chosen venue's policy, and write the disclosure statement once, in `paper/DECISIONS.md`, to be used verbatim in the manuscript's acknowledgements or methods. This is a precondition of 14.7, and 14.1.2 may depend on it.
- **14.1.6 Licence and place.** The manuscript under CC BY 4.0 (arXiv offers it†, and it is what most open-access journals require), its figures included, which is compatible with the diagrams being generated from MIT code. `paper/` in this repository (recommended: the freshness check of its numbers then runs in CI beside the code they count), kept out of the sdist and the wheels (`MANIFEST.in`, and `pyproject.toml`'s `sdist.exclude` if scikit-build-core packs it: *verify first*), out of the docs build and out of the SonarCloud and duplication scans (`sonar-project.properties`, `tools/dup_report.py`).
- **14.1.7 The version described.** A paper describes one release. Choose it (the release current when 14.4.5 is run), and from then on the text says "version X.Y.Z" where it states a count or a number; later releases do not reopen the manuscript.
- **Done when.** `paper/DECISIONS.md` holds each decision with its date and who took it, and the consents are recorded there by name and date.

### 14.3 Related work and bibliography {#paper-related}

**S–M**

- **State today.** The comparison is `paper/tools.csv` (a source for each cell), the bibliography `paper/references.bib` with 18 entries, nine with a DOI. `tools/check_bib.py` compares them with doi.org and runs in the `paper` workflow; it has not run with network access yet, and the DOIs, titles and years were confirmed from search results only.
- **14.3.2 The bibliography.** Run `tools/check_bib.py` where doi.org can be reached (the `paper` workflow does) and correct what it finds; open the entries without a DOI. Then collect the author-year mentions of the documentation (`grep -rhoE "\([A-Z][a-z]+( et al\.| and [A-Z][a-z]+)? [12][0-9]{3}\)" doc/`) into a `doc/references.md` the pages can link to, each resolved the same way.
- **14.3.3 Format specifications** are cited as specifications (title, organisation, version, URL, date read), from the [specification index](#specification-index) once its entries have been opened and their † removed.
- **Done when.** `tools/check_bib.py` passes with every DOI resolved.

### 14.4 Experiments {#paper-experiments}

What is measured for the paper, fixed before it is run. **M–L**

- **State today.** The protocol (`paper/experiments/README.md`), the comparison (`benchmark/compare.py`: reading and writing of eight formats, five operations, scaling over threads with digests) and `paper/experiments/run_all.sh` exist, and the results of tiers S and M for release 23.1.1 on a virtual machine with four cores are committed. The manuscript's numbers and tables are made from them.
- **Steps.**
  - **14.4.5 The final runs.** At the version of 14.1.7 and with the compared tools at their current releases (`tools/lock_requirements.py paper --upgrade`), on a machine the authors can name: tiers S and M, and L (ten million cells, some 32 GB of memory), which has never run. Read section 8 of the manuscript against the new tables. Archive the results and scripts with the tag on Zenodo and cite the record in the availability section.
- **Done when.** The committed results are those of the described version on the authors' machine.

### 14.7 Review and submission {#paper-submission}

**S, calendar-bound**

- **State today.** Waits for 14.1 and 14.4.5. The checklist is `paper/REVIEW.md` and what to enter on arXiv `paper/arxiv_metadata.md`; neither has been used.
- **14.7.1 Internal review.** Each author signs the rows of `paper/REVIEW.md`; then one outside reader from the field, if the authors can find one.
- **14.7.2 Posting to arXiv.** By an author, from their own account: this is not an agent's step. The metadata prepared in `paper/arxiv_metadata.md` for pasting: title, authors as arXiv formats them, the abstract (plain text, within the limit, no LaTeX beyond what arXiv renders†), comments ("N pages, M figures; software at `<URL>`"), primary and cross-list categories (14.1.3), MSC and ACM classes, the licence (14.1.6), the report number or DOI fields left empty. Ancillary files†: the reproduction scripts' archive, or a pointer to the Zenodo record if size forbids. Read arXiv's own preview PDF before confirming: its TeX run, not the local one, is the published one.
- **14.7.3 After the identifier exists.** In one change: `preferred-citation` (type `article`, the arXiv identifier and its DOI `10.48550/arXiv.<id>`†) in `CITATION.cff`, keeping the software citation as the top-level entry; a *How to cite* section in `README.md` and [the overview](../index.md) with a BibTeX entry for the paper and one for the software; an arXiv badge beside the others in `README.md`; the Zenodo record's related identifiers (`isSupplementTo` the paper†); the paper named in `CHANGELOG.md`; the `Citation` fields of the R and Julia packages (`inst/CITATION` for R: *verify first* that the package has none).
- **14.7.4 The journal.** Submission on the journal's class, on a branch of `paper/` with the class applied, with a cover letter, suggested reviewers where asked, and the code and data availability statements the journal's policy requires; review responses as commits on that branch with a `paper/RESPONSE.md`; on acceptance, a new arXiv version with the journal reference and DOI filled in, and `preferred-citation` updated to the journal article.
- **14.7.5 The short note**, if 14.1.1 kept it: `paper/joss/paper.md` and `paper.bib` on JOSS's format†, written from the long paper's sections 1, 2 and 11, built by JOSS's own action† in the `paper` job; its pre-submission checklist (an OSI licence, a statement of need, installation and contribution instructions, automated tests, a tagged archived release) is already met by the repository, *verify first* each line against the current checklist.
- **Done when.** The arXiv identifier is in `CITATION.cff` and resolves, and the repository at the tag of 14.1.7 reproduces the tier S numbers of the posted PDF.

---

---

[← Back to Roadmap overview](../roadmap.md)
