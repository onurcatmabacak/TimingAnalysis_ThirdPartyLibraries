.PHONY: help venv images digests plan prepare smoke smoke-test tools compare score limits phase multiband report test test-cov lint check-docs validate audit catalog demo control clean

help:
	@echo "make venv       - create .venv with host orchestration deps"
	@echo "make images     - build qpo/base and every tool image"
	@echo "make digests    - record image IDs/digests"
	@echo "make demo       - simulate a QPO, run the planner's choice, compare and report"
	@echo "make control    - pure-noise control: no QPO should reach consensus"
	@echo "make plan       - plan the demo source"
	@echo "make tools      - run all compatible local tools on the demo source"
	@echo "make compare    - cross-tool comparison and consensus"
	@echo "make score      - injection-recovery score (synthetic only)"
	@echo "make limits     - 90% upper limits for non-detections"
	@echo "make phase      - phase-resolved event analysis"
	@echo "make multiband  - cross-band coherence/lag
	@echo "make report     - HTML/Markdown report"
	@echo "make validate   - JSON-schema validation of every tool result"
	@echo "make audit      - repository layout and data-hygiene audit"
	@echo "make catalog    - SHA-256 catalogue of outputs"
	@echo "make test       - pytest"
	@echo "make smoke-test - Docker CI smoke test (images + tools + consensus + limit)"
	@echo "make lint       - ruff error checks"
	@echo "make check-docs - registry/docs consistency"

DEMO = SYNTH_QPO_X-ray

venv:
	uv venv .venv
	uv pip install --python .venv/bin/python -r requirements.txt -r requirements-dev.txt

images:
	bash pipeline/runners/build_images.sh

digests:
	bash pipeline/runners/record_image_digests.sh

plan:
	.venv/bin/python pipeline/plan_analysis.py --source $(DEMO)

prepare:
	.venv/bin/python pipeline/prepare_inputs.py --source $(DEMO) --force

demo: images
	.venv/bin/python pipeline/simulate.py --key $(DEMO) --duration 20000 --dt 0.1 \
		--qpo-freq 1.5 --qpo-rms 0.15 --qpo-q 8 --red-rms 0.0 --seed 7
	.venv/bin/python pipeline/prepare_inputs.py --source $(DEMO) --force
	.venv/bin/python pipeline/run_tools.py --source $(DEMO) --auto --jobs 2
	.venv/bin/python pipeline/collect_results.py
	.venv/bin/python pipeline/compare_qpo_tools.py --source $(DEMO)
	.venv/bin/python pipeline/score_fits.py --source $(DEMO)
	.venv/bin/python pipeline/upper_limits.py --source $(DEMO) --frequencies 1.5
	.venv/bin/python pipeline/make_report.py --source $(DEMO)
	.venv/bin/python pipeline/validate_outputs.py

control: images
	.venv/bin/python pipeline/simulate.py --key SYNTH_NOQPO_X-ray --duration 20000 --dt 0.1 \
		--qpo-rms 0.0 --red-rms 0.0 --seed 11
	.venv/bin/python pipeline/prepare_inputs.py --source SYNTH_NOQPO_X-ray --force
	.venv/bin/python pipeline/run_tools.py --source SYNTH_NOQPO_X-ray \
		--tools pds_lorentz,stingray_pds,stingray_dynamical,hendrics_pds,astropy_lsp,pyastronomy_glsp,wwz_libwwz,wavelet_morlet,pdm_phase,gp_celerite,bayes_lorentz,emd_hht,vmd_qpo \
		--jobs 3 --force --timeout 1200
	.venv/bin/python pipeline/collect_results.py
	.venv/bin/python pipeline/compare_qpo_tools.py --source SYNTH_NOQPO_X-ray
	.venv/bin/python pipeline/score_fits.py --source SYNTH_NOQPO_X-ray
	.venv/bin/python pipeline/upper_limits.py --source SYNTH_NOQPO_X-ray --frequencies 1.5
	.venv/bin/python pipeline/make_report.py --source SYNTH_NOQPO_X-ray
	.venv/bin/python pipeline/validate_outputs.py

tools: images
	.venv/bin/python pipeline/run_tools.py --source $(DEMO) --auto --jobs 2

compare:
	.venv/bin/python pipeline/compare_qpo_tools.py --source $(DEMO)

score:
	.venv/bin/python pipeline/score_fits.py --source $(DEMO)

limits:
	.venv/bin/python pipeline/upper_limits.py --source $(DEMO) --frequencies 1.5

multiband: images
	.venv/bin/python pipeline/simulate.py --key SYNTH_MB_X-ray --duration 2000 --dt 0.1 --qpo-freq 0.5 --qpo-rms 0.1 --qpo-q 20 --red-rms 0.0 --seed 5 --noise-seed 51 --class bh_lmxb --band X-ray
	.venv/bin/python pipeline/simulate.py --key SYNTH_MB_optical --duration 2000 --dt 0.1 --qpo-freq 0.5 --qpo-rms 0.1 --qpo-q 20 --red-rms 0.0 --seed 5 --noise-seed 52 --class agn --band optical
	.venv/bin/python pipeline/prepare_inputs.py --source SYNTH_MB_X-ray --force
	.venv/bin/python pipeline/prepare_inputs.py --source SYNTH_MB_optical --force
	.venv/bin/python pipeline/run_multiband.py --source1 SYNTH_MB_X-ray --source2 SYNTH_MB_optical

phase: images
	.venv/bin/python pipeline/simulate_events.py --key SYNTH_PHASE_X-ray
	.venv/bin/python pipeline/prepare_inputs.py --source SYNTH_PHASE_X-ray --force
	.venv/bin/python pipeline/run_tools.py --source SYNTH_PHASE_X-ray --tools phase_resolved --force

report:
	.venv/bin/python pipeline/make_report.py --source $(DEMO)

test:
	.venv/bin/python -m pytest -q

test-cov:
	.venv/bin/python -m pytest --cov=pipeline --cov=Tools --cov-report=term

lint:
	.venv/bin/ruff check pipeline Tools tests

check-docs:
	.venv/bin/python pipeline/check_docs.py

smoke-test:
	.venv/bin/python pipeline/smoke_test.py

validate:
	.venv/bin/python pipeline/validate_outputs.py

audit:
	.venv/bin/python pipeline/audit_repo.py

catalog:
	.venv/bin/python pipeline/build_output_manifest.py

smoke: images smoke-test audit validate test

clean:
	rm -rf work outputs/report outputs/comparison outputs/scores
