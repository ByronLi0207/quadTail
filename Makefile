SHELL := /bin/sh

WORK ?= $(CURDIR)/.work
WORK_DIR := $(if $(filter /%,$(WORK)),$(WORK),$(CURDIR)/$(WORK))
PKG_VERSION := $(shell sed -n 's/^Version: //p' DESCRIPTION)
R ?= R
RSCRIPT ?= Rscript
PACKAGE_FILES := DESCRIPTION NAMESPACE LICENSE R inst man tests
CHECK_FLAGS ?= --no-manual

.DEFAULT_GOAL := all
.PHONY: all install test check

all: install
	QUADTAIL_WORK="$(WORK_DIR)" sh validation/setup-comparisons.sh
	TMPDIR="$(WORK_DIR)/tmp" R_LIBS_USER="$(WORK_DIR)/library" \
	    QUADTAIL_PYTHON="$(WORK_DIR)/venv/bin/python" \
	    QUADTAIL_BACH="$(WORK_DIR)/bach/bach" QUADTAIL_VALIDATION_TMP="$(WORK_DIR)/tmp" \
	    sh validation/run.sh
	PYTHONDONTWRITEBYTECODE=1 "$(WORK_DIR)/venv/bin/python" validation/prove_range.py
	TMPDIR="$(WORK_DIR)/tmp" R_LIBS_USER="$(WORK_DIR)/library" \
	    $(RSCRIPT) --vanilla validation/build_presentation.R
	TMPDIR="$(WORK_DIR)/tmp" R_LIBS_USER="$(WORK_DIR)/library" \
	    $(RSCRIPT) --vanilla validation/build_presentation.R --verify
	MPLCONFIGDIR="$(WORK_DIR)/mpl-cache" PYTHONDONTWRITEBYTECODE=1 \
	    "$(WORK_DIR)/venv/bin/python" validation/plot_presentation.py
	$(MAKE) check

install:
	mkdir -p "$(WORK_DIR)/tmp" "$(WORK_DIR)/library"
	TMPDIR="$(WORK_DIR)/tmp" $(R) CMD INSTALL --library="$(WORK_DIR)/library" .

test: install
	@set -eu; \
	for test in tests/*.R; do \
	    echo "Running $$test"; \
	    TMPDIR="$(WORK_DIR)/tmp" R_LIBS_USER="$(WORK_DIR)/library" $(RSCRIPT) --vanilla "$$test"; \
	done

check:
	mkdir -p "$(WORK_DIR)/tmp" "$(WORK_DIR)/check" "$(WORK_DIR)/library"
	@set -eu; \
	stage=$$(mktemp -d "$(WORK_DIR)/tmp/source.XXXXXX"); \
	trap 'rm -rf "$$stage"' EXIT; \
	mkdir "$$stage/quadTail"; \
	cp -R $(PACKAGE_FILES) "$$stage/quadTail/"; \
	cd "$(WORK_DIR)/check"; \
	TMPDIR="$(WORK_DIR)/tmp" $(R) CMD build "$$stage/quadTail"; \
	TMPDIR="$(WORK_DIR)/tmp" R_LIBS_USER="$(WORK_DIR)/library" \
	    $(R) CMD check $(CHECK_FLAGS) "quadTail_$(PKG_VERSION).tar.gz"
