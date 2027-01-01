.PHONY: install analysis notebook all clean

install:
	Rscript R/install_packages.R

analysis:
	Rscript R/run_analysis.R

notebook:
	jupyter nbconvert --to notebook --execute notebooks/analysis.ipynb --output analysis.ipynb --ExecutePreprocessor.timeout=3600

python-notebook:
	python3 scripts/build_python_notebook.py
	jupyter nbconvert --to notebook --execute notebooks/analysis_python.ipynb --output analysis_python.ipynb --ExecutePreprocessor.timeout=3600

all: analysis

clean:
	rm -f figures/*.png results/*.csv results/*.txt data/airway_se.rds
