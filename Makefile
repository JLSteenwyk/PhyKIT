## Install, develop, and testing make commands
install:
	# install so phykit command is available in terminal
	pip install .

develop:
	# install in editable/development mode
	pip install -e .

test: test.unit test.integration

test.unit:
	python -m pytest -m "not (integration or validation)"

test.integration:
	rm -rf output/
	mkdir output/
	python -m pytest --basetemp=output -m "integration"
	rm -f test.fa test.occupancy test.partition

test.validation:
	python -m pytest -m "validation" tests/validation

test.fast:
	python -m pytest -m "not (integration or slow or validation)"
	rm -rf output/
	mkdir output/
	python -m pytest --basetemp=output -m "integration and not slow" -vv
	rm -f test.fa test.occupancy test.partition

# used by GitHub actions during CI workflow
test.coverage: coverage.unit coverage.integration

# Reproduce a local aggregate comparable across coverage-improvement commits.
coverage.combined:
	python -m coverage erase
	python -m pytest --cov=phykit --cov-branch -m "not (integration or validation)" --cov-report=
	rm -rf output/
	mkdir output/
	python -m pytest --basetemp=output --cov=phykit --cov-branch --cov-append -m "integration" --cov-report=
	python -m coverage report --precision=2 --fail-under=91.5
	python -m coverage json -o output/combined.coverage.json

coverage.unit:
	python -m pytest --cov=phykit --cov-branch --cov-fail-under=90 -m "not (integration or validation)" --cov-report=xml:unit.coverage.xml

coverage.integration:
	rm -rf output/
	mkdir output/
	python -m pytest --basetemp=output --cov=phykit --cov-branch -m "integration" --cov-report=xml:integration.coverage.xml
