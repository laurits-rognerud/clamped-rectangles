# The first clamped-plate eigenvalue of a rectangle

**Laurits Nitter Rognerud · Version 2 · 22 December 2026**

[Read the paper](Clamped-Rectangles-v2.pdf) · [LaTeX source](Clamped-Rectangles-v2.tex) · [Verification script](verify.py) · [Research index](https://github.com/laurits-rognerud/math-research-index)

**AI produced this proof. No human expert has reviewed it.** ChatGPT generated the proof, manuscript and verification script in a session directed by Laurits Nitter Rognerud. Corrections and references to earlier work are welcome.

## Result

The draft gives a quantitative argument that the square uniquely minimizes the first clamped-plate eigenvalue among rectangles of fixed area, up to rigid motions. The displacement and its normal derivative both vanish at the boundary.

Let $R_r$ be the unit-area rectangle with sides $\sqrt{r}$ and $1/\sqrt{r}$ for $r>0$. Write $\lambda$ for the lowest eigenvalue of the clamped biharmonic operator, $\mu=\lambda(R_1)$ for the value on the square and $c=(r^2+r^{-2})/2$. Let $b=k^4$, where $k$ is the first positive root of $\cos k\cosh k=1$, and put $L=\mu-2b-2\pi^4$. The proposed inequality is

$$
\lambda(R_r)-\mu \ge (c-1)\left(2b-\frac{L}{c}\right)
\ge (c-1)(4b+2\pi^4-1296).
$$

The explicit coefficient is $901.0737890297\ldots$. The factor $c-1=(r-r^{-1})^2/2$ vanishes only at the square.

## What to check

[Buoso and Freitas, Theorem 3.5](https://arxiv.org/abs/1908.06483) give the lower bound $2bc+2\pi^4$. The argument here adds $L/c$, which recovers the square eigenvalue at $r=1$. The key steps on page 2 are the square completion in (3) and the use of the mixed derivative to control the antisymmetric component in (4).

Page 3 records the searches of arXiv, GitHub and Zenodo through 22 December 2026. Those searches found no earlier proof of the fixed-area rectangle result. No priority claim is made.

## Reproduction

Run the checker from the repository root. It was tested with Python 3.12 and SymPy 1.14.

~~~sh
python3 -m pip install sympy==1.14.0
python3 verify.py
~~~

The script brackets the beam root and the explicit coefficient using rational arithmetic. It also checks the beam determinant, the trial quotient of 1296, the numerical comparison in (4) and the algebra leading to (1). The functional-analytic arguments require separate review.

To rebuild the PDF with TeX Live and Latin Modern, run

~~~sh
pdflatex -halt-on-error Clamped-Rectangles-v2.tex
pdflatex -halt-on-error Clamped-Rectangles-v2.tex
~~~
