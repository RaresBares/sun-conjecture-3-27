# Build the paper and copy the PDF to the top level of the repository.
.PHONY: all clean
all:
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error paper.tex
	cp paper/paper.pdf paper.pdf

clean:
	cd paper && latexmk -C paper.tex
