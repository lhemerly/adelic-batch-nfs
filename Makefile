ARCH ?= sm_75

all: theory

theory:
	python3 theory/at_fan_collapse_proof.py
	python3 theory/early_abort_ecm_schedules.py

gpu:
	nvcc -O3 -arch=$(ARCH) -lineinfo src/adelic_batchnfs_v3_1.cu -o adelic_batchnfs_v3_1
	./adelic_batchnfs_v3_1

paper:
	cd paper && pdflatex -interaction=nonstopmode adelic_batch_nfs_paper.tex && pdflatex -interaction=nonstopmode adelic_batch_nfs_paper.tex

clean:
	rm -f adelic_batchnfs_v3_1 paper/*.aux paper/*.log paper/*.out
