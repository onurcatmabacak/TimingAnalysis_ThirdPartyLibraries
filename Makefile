.PHONY: help venv images heasoft-official digests plan prepare smoke smoke-test tools compare score limits fixed-limits phase multiband report test test-cov lint check-docs validate audit catalog release-bundle survey-products demo control clean

help:
	@echo "make venv       - create .venv with host orchestration deps"
	@echo "make images     - build qpo/base and every light tool image (no HEASoft)"
	@echo "make heasoft-official - ON-DEMAND official HEASoft 6.37.1 image (~12.5 GB, not in CI)"
	@echo "make digests    - record image IDs/digests"
	@echo "make demo       - simulate a QPO, run the planner's choice, compare and report"
	@echo "make control    - pure-noise control: no QPO should reach consensus"
	@echo "make plan       - plan the demo source"
	@echo "make tools      - run all compatible local tools on the demo source"
	@echo "make compare    - cross-tool comparison and consensus"
	@echo "make score      - injection-recovery score (synthetic only)"
	@echo "make limits     - 90% upper limits for non-detections"
	@echo "make fixed-limits - fixed-frequency WWZ/GP upper limits"
	@echo "make phase      - phase-resolved event analysis"
	@echo "make multiband  - cross-band coherence/lag"
	@echo "make report     - HTML/Markdown report"
	@echo "make validate   - JSON-schema validation of every tool result"
	@echo "make audit      - repository layout and data-hygiene audit"
	@echo "make catalog    - SHA-256 catalogue of outputs"
	@echo "make release-bundle - deterministic text-only bundle under dist/ (zstd + SHA256SUMS)"
	@echo "make survey-products - offline survey aggregate + null-calibration report (no Docker)"
	@echo "make test       - pytest"
	@echo "make smoke-test - Docker CI smoke test (images + tools + consensus + limit)"
	@echo "make lint       - ruff error checks"
	@echo "make check-docs - registry/docs consistency"

PYTHON ?= .venv/bin/python
RUFF ?= .venv/bin/ruff

DEMO = SYNTH_QPO_X-ray

venv:
	uv venv .venv
	uv pip install --python $(PYTHON) -r requirements.txt -r requirements-dev.txt

images:
	@if [ "$${FORCE_IMAGES:-0}" != "1" ] \
	   && docker image inspect qpo/base:latest >/dev/null 2>&1 \
	   && docker image inspect qpo/badmet:latest >/dev/null 2>&1 \
	   && docker image inspect qpo/spectral_fit:latest >/dev/null 2>&1; then \
	  echo "qpo images present (FORCE_IMAGES=1 make images to rebuild)"; \
	else \
	  bash pipeline/runners/build_images.sh; \
	fi

# On demand only: the official HEASoft image is ~12.5 GB and is never built
# by CI.  It is needed only for qpo/xronos_pds (see docs/CI.md).
heasoft-official:
	bash Tools/heasoft/build_official.sh

digests:
	bash pipeline/runners/record_image_digests.sh

push-images:
	bash pipeline/runners/push_images.sh

plan:
	$(PYTHON) pipeline/plan_analysis.py --source $(DEMO)

prepare:
	$(PYTHON) pipeline/prepare_inputs.py --source $(DEMO) --force

demo: images
	$(PYTHON) pipeline/simulate.py --key $(DEMO) --duration 20000 --dt 0.1 \
		--qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.0 --seed 7
	$(PYTHON) pipeline/prepare_inputs.py --source $(DEMO) --force
	$(PYTHON) pipeline/run_tools.py --source $(DEMO) --auto --jobs 2
	$(PYTHON) pipeline/collect_results.py
	$(PYTHON) pipeline/compare_qpo_tools.py --source $(DEMO)
	$(PYTHON) pipeline/score_fits.py --source $(DEMO)
	$(PYTHON) pipeline/upper_limits.py --source $(DEMO) --frequencies 1.5
	$(PYTHON) pipeline/make_report.py --source $(DEMO)
	$(PYTHON) pipeline/validate_outputs.py

control: images
	$(PYTHON) pipeline/simulate.py --key SYNTH_NOQPO_X-ray --duration 20000 --dt 0.1 \
		--qpo-rms 0.0 --red-rms 0.0 --seed 11
	$(PYTHON) pipeline/prepare_inputs.py --source SYNTH_NOQPO_X-ray --force
	$(PYTHON) pipeline/run_tools.py --source SYNTH_NOQPO_X-ray \
		--tools pds_lorentz,stingray_pds,stingray_dynamical,hendrics_pds,astropy_lsp,pyastronomy_glsp,wwz_libwwz,wavelet_morlet,pdm_phase,gp_celerite,bayes_lorentz,qpo_estimation,qpoml,emd_hht,vmd_qpo,vmd4qpo \
		--jobs 3 --force --timeout 1200
	$(PYTHON) pipeline/collect_results.py
	$(PYTHON) pipeline/compare_qpo_tools.py --source SYNTH_NOQPO_X-ray
	$(PYTHON) pipeline/score_fits.py --source SYNTH_NOQPO_X-ray
	$(PYTHON) pipeline/upper_limits.py --source SYNTH_NOQPO_X-ray --frequencies 1.5
	$(PYTHON) pipeline/make_report.py --source SYNTH_NOQPO_X-ray
	$(PYTHON) pipeline/validate_outputs.py

tools: images
	$(PYTHON) pipeline/run_tools.py --source $(DEMO) --auto --jobs 2

compare:
	$(PYTHON) pipeline/compare_qpo_tools.py --source $(DEMO)

score:
	$(PYTHON) pipeline/score_fits.py --source $(DEMO)

limits:
	$(PYTHON) pipeline/upper_limits.py --source $(DEMO) --frequencies 1.5

fixed-limits:
	$(PYTHON) pipeline/run_fixed_limits.py --source $(DEMO) --frequency 1.5

verify-archival: images
	$(PYTHON) pipeline/verify_archival.py

verify-multiband: images
	$(PYTHON) pipeline/verify_multiband.py

multiband: images
	$(PYTHON) pipeline/simulate.py --key SYNTH_MB_X-ray --duration 2000 --dt 0.1 --qpo-freq 0.5 --qpo-rms 0.1 --qpo-q 20 --red-rms 0.0 --seed 5 --noise-seed 51 --class bh_lmxb --band X-ray
	$(PYTHON) pipeline/simulate.py --key SYNTH_MB_optical --duration 2000 --dt 0.1 --qpo-freq 0.5 --qpo-rms 0.1 --qpo-q 20 --red-rms 0.0 --seed 5 --noise-seed 52 --class agn --band optical
	$(PYTHON) pipeline/prepare_inputs.py --source SYNTH_MB_X-ray --force
	$(PYTHON) pipeline/prepare_inputs.py --source SYNTH_MB_optical --force
	$(PYTHON) pipeline/run_multiband.py --source1 SYNTH_MB_X-ray --source2 SYNTH_MB_optical

badmet: images
	$(PYTHON) pipeline/run_tools.py --source SYNTH_QPO_X-ray --tools badmet \
		--config configs/badmet/default.json --force --timeout 1800

verify-badmet: images
	docker run --rm --network none --user $$(id -u):$$(id -g) -e HOME=/tmp \
		-e QPO_IN_CONTAINER=1 -v "$(CURDIR):/work" -w /work \
		--entrypoint python qpo/badmet:latest -m Tools.badmet.verify \
		--out outputs/badmet_verification

spectral-fit: images
	$(PYTHON) pipeline/run_spectral_fit.py --source SYNTH_PHASE_X-ray --force

phase: images
	$(PYTHON) pipeline/simulate_events.py --key SYNTH_PHASE_X-ray
	$(PYTHON) pipeline/prepare_inputs.py --source SYNTH_PHASE_X-ray --force
	$(PYTHON) pipeline/run_tools.py --source SYNTH_PHASE_X-ray --tools phase_resolved,spectral_timing --force

report:
	$(PYTHON) pipeline/make_report.py --source $(DEMO)

test:
	$(PYTHON) -m pytest -q

test-cov:
	$(PYTHON) -m pytest --cov=pipeline --cov=Tools --cov-fail-under=40 --cov-report=term

lint:
	$(RUFF) check pipeline Tools tests

check-docs:
	$(PYTHON) pipeline/check_docs.py

smoke-test:
	$(PYTHON) pipeline/smoke_test.py

validate:
	$(PYTHON) pipeline/validate_outputs.py

audit:
	$(PYTHON) pipeline/audit_repo.py

catalog:
	$(PYTHON) pipeline/build_output_manifest.py

release-bundle:
	PYTHON="$(PYTHON)" bash pipeline/runners/make_release_bundle.sh

# Offline only: re-aggregate the available survey products and print the
# null-calibration report from cached envelopes.  No Docker, no new runs.
survey-products:
	$(PYTHON) pipeline/xronos_survey_aggregate.py
	$(PYTHON) pipeline/xronos_null_calibration.py --report-only

smoke: images smoke-test audit validate test

clean:
	rm -rf work outputs/report outputs/comparison outputs/scores
