# levioSAM2 for ancient DNA - reproduction entry points.
#   make paper      rebuild figure data, numbers, figures, workbook and manuscript from tables/   (minutes; tested)
#   make check      compare the rebuilt outputs with the checksums of the submitted versions
#   make full       re-run everything from raw reads (days of CPU; see workflow/README.md)
#   make envs-paper / make envs-full   create the conda environments
SHELL := /bin/bash
CONDA ?= $(shell command -v micromamba || command -v mamba || command -v conda)
PAPER_ENV ?= l2a-paper
# RUN is the command prefix that puts the paper environment on the PATH; run_all.sh sets it empty because it
# already runs make inside the environment.
RUN ?= $(CONDA) run -n $(PAPER_ENV)

.PHONY: paper derive figures workbook manuscript check envs-paper envs-full full clean

paper: derive figures workbook manuscript check

envs-paper:
	@$(CONDA) env list | grep -q "$(PAPER_ENV)" || $(CONDA) env create -y -n $(PAPER_ENV) -f envs/paper.yml

derive:
	mkdir -p logs fig_data wb numbers
	$(RUN) python derive/01_derive_tables_and_numbers.py > logs/derive.log
	$(RUN) python derive/03_revision_tracks.py > logs/derive_revision.log

figures: derive
	mkdir -p fig
	$(RUN) Rscript R/01_figure1.R > logs/figure1.log 2>&1
	$(RUN) Rscript R/02_supplementary_figures.R > logs/supplementary_figures.log 2>&1
	$(RUN) Rscript R/03_supplementary_figure10.R > logs/supplementary_figure10.log 2>&1
	$(RUN) Rscript R/04_revision_figures.R > logs/revision_figures.log 2>&1

workbook: derive
	$(RUN) Rscript R/00_make_workbook.R > logs/workbook.log 2>&1

manuscript: derive figures
	$(RUN) python ms/build.py
	$(RUN) bash ms/render.sh

check:
	$(RUN) python tests/check_reproduction.py

envs-full:
	for e in leviosam adnaqc gargammel simbench mhc-liftoff mhc-py adna-fetch; do \
	  $(CONDA) env list | awk '{print $$1}' | grep -qx "$$e" || $(CONDA) env create -y -n $$e -f envs/$$e.yml; done

full:
	bash workflow/full_pipeline.sh all

clean:
	rm -rf fig_data wb logs numbers/N_all.json numbers/N_part*.json ms/Manuscript.* ms/Supplementary_Information.* leviosam2_aDNA_results_workbook.xlsx
