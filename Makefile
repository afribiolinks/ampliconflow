REGISTRY ?= ghcr.io/ampliconflow
VERSION  ?= 0.1.1

.PHONY: help init lint stub test test-python docker-build docker-push clean

help: ## Show this help
	@grep -E '^[a-zA-Z_-]+:.*?## .*$$' $(MAKEFILE_LIST) | awk 'BEGIN{FS=":.*?## "}{printf "  \033[36m%-18s\033[0m %s\n", $$1, $$2}'

init: ## Make helper scripts executable (required after fresh clone/zip)
	chmod +x bin/*.py bin/*.R assets/*.sh tests/*.sh tests/*.py

lint: ## Basic syntax checks (groovy/py/R)
	@echo ">> python compile check"
	@python3 -m compileall -q bin tests || (echo "python compile failed" && exit 1)
	@echo ">> R parse check (if Rscript available)"
	@command -v Rscript >/dev/null && for f in bin/*.R; do Rscript -e "invisible(parse(\"$$f\"))" || exit 1; done || echo "   Rscript not installed - skipped"
	@echo ">> nextflow lint (if nextflow available)"
	@command -v nextflow >/dev/null && for f in main.nf nextflow.config conf/*.config modules/local/*/main.nf; do nextflow lint -o concise $$f || exit 1; done || echo "   nextflow not installed - skipped"

stub: ## Check the pipeline wiring on all test profiles in seconds (no containers)
	for p in test test_longread test_its; do nextflow run . -profile $$p -stub-run || exit 1; done

ENGINE ?= docker
test: init ## Run the full pipeline on the synthetic dataset (needs nextflow + a container engine)
	for p in test test_longread test_its; do nextflow run . -profile $$p,$(ENGINE) || exit 1; done

test-python: ## Run the pure-Python stage tests (no nextflow/R required)
	bash tests/test_python_layer.sh

docker-build: ## Build the three container images
	docker build -t $(REGISTRY)/tools:$(VERSION) -f containers/Dockerfile.tools .
	docker build -t $(REGISTRY)/r-amplicon:$(VERSION) -f containers/Dockerfile.r-amplicon .
	docker build -t $(REGISTRY)/python:$(VERSION) -f containers/Dockerfile.python .

docker-push: docker-build ## Push the images
	docker push $(REGISTRY)/tools:$(VERSION)
	docker push $(REGISTRY)/r-amplicon:$(VERSION)
	docker push $(REGISTRY)/python:$(VERSION)

clean: ## Remove run artefacts
	rm -rf work results* .nextflow* .nextflow.log*