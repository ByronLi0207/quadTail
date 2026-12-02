SHELL := /bin/sh

WORK ?= $(CURDIR)/.work
PKG_VERSION := $(shell sed -n 's/^Version: //p' DESCRIPTION)
R ?= R
RSCRIPT ?= Rscript
CHECK_FLAGS ?= --no-manual

.DEFAULT_GOAL := all
.PHONY: all install test check

all: install
	QUADTAIL_WORK="$(WORK)" sh validation/setup-comparisons.sh
	TMPDIR="$(WORK)/tmp" R_LIBS_USER="$(WORK)/library" \
	    QUADTAIL_PYTHON="$(WORK)/venv/bin/python" \
	    QUADTAIL_BACH="$(WORK)/bach/bach" QUADTAIL_VALIDATION_TMP="$(WORK)/tmp" \
	    sh validation/run.sh
	"$(WORK)/venv/bin/python" validation/prove_range.py
	TMPDIR="$(WORK)/tmp" R_LIBS_USER="$(WORK)/library" \
	    $(RSCRIPT) --vanilla validation/build_presentation.R
	TMPDIR="$(WORK)/tmp" R_LIBS_USER="$(WORK)/library" \
	    $(RSCRIPT) --vanilla validation/build_presentation.R --verify
	$(MAKE) check

install:
	mkdir -p "$(WORK)/tmp" "$(WORK)/library"
	TMPDIR="$(WORK)/tmp" $(R) CMD INSTALL --library="$(WORK)/library" .

test: install
	TMPDIR="$(WORK)/tmp" R_LIBS_USER="$(WORK)/library" $(RSCRIPT) --vanilla tests/test-tail.R

check:
	mkdir -p "$(WORK)/tmp" "$(WORK)/check" "$(WORK)/library"
	cd "$(WORK)/check" && TMPDIR="$(WORK)/tmp" $(R) CMD build "$(CURDIR)"
	cd "$(WORK)/check" && TMPDIR="$(WORK)/tmp" R_LIBS_USER="$(WORK)/library" \
	    $(R) CMD check $(CHECK_FLAGS) "quadTail_$(PKG_VERSION).tar.gz"
