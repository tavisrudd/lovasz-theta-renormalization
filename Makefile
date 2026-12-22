.PHONY: all figures pdf verify clean

all: figures pdf

figures:
	uv run --with numpy --with scipy --with matplotlib python3 figures/generate_figures.py

pdf: main.pdf

main.pdf: main.tex disclosure.tex
	pdflatex -interaction=nonstopmode -halt-on-error main.tex
	pdflatex -interaction=nonstopmode -halt-on-error main.tex

verify:
	uv run --with numpy --with scipy python3 verification/verify_all.py

clean:
	rm -f main.aux main.log main.out main.toc main.fls main.fdb_latexmk
