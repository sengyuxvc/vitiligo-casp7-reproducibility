PYTHON ?= python3
FIGURE_DIR ?= figures/generated
AUDIT_OUT ?= supplementary/generated/JID_Supplementary_Data_S1_genetic_audit.tsv

.PHONY: figures genetic-audit qa manifest verify reproduce clean-generated

figures:
	mkdir -p $(FIGURE_DIR)
	$(PYTHON) scripts/97_plot_JID_v0.9_figures.py --input-root . --output-dir $(FIGURE_DIR)

genetic-audit:
	mkdir -p $$(dirname $(AUDIT_OUT))
	$(PYTHON) scripts/101_build_JID_v0.9_supplementary_genetic_audit.py --input-root . --output $(AUDIT_OUT)

qa: figures genetic-audit
	$(PYTHON) scripts/100_QA_JID_v0.9_figures.py --input-root . --revision-root . --figure-dir $(FIGURE_DIR)
	cmp $(AUDIT_OUT) supplementary/JID_Supplementary_Data_S1_genetic_audit_v0.9.tsv

manifest:
	$(PYTHON) scripts/build_manifest.py .

verify:
	$(PYTHON) scripts/verify_release.py .

reproduce: qa manifest verify

clean-generated:
	rm -rf figures/generated supplementary/generated
