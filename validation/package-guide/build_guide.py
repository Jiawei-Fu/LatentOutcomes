from pathlib import Path
from reportlab.platypus import (SimpleDocTemplate, Paragraph, Spacer, PageBreak, Table,
    TableStyle, Preformatted, Flowable)
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib import colors
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont

import argparse
import os
import re
from reportlab import rl_config
rl_config.invariant = True

PACKAGE = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description="Build the paper-linked LatentOutcomes PDF guide")
parser.add_argument("data_dir", type=Path, help="results from run-examples.R")
parser.add_argument("--output", type=Path, default=PACKAGE / "inst/guides/LatentOutcomes-package-guide.pdf")
parser.add_argument("--font-dir", type=Path, action="append", default=[], help="directory with Arial or DejaVu TTF files (repeatable)")
args = parser.parse_args()
HERE, OUT = args.data_dir, args.output
OUT.parent.mkdir(parents=True, exist_ok=True)
VERSION = re.search(r"^Version:\s*(\S+)", (PACKAGE / "DESCRIPTION").read_text(), re.M).group(1)
if (HERE / "version.txt").read_text().strip() != VERSION:
    parser.error("Regenerate example results for this package version.")
# Probe standard system font locations, allowing caller-specified directories first.
font_dirs = [*args.font_dir, Path("/System/Library/Fonts/Supplemental"), Path("/Library/Fonts"),
             Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts",
             Path("/usr/share/fonts/truetype/dejavu"), Path("/usr/share/fonts/dejavu-sans-fonts"),
             Path("/usr/share/fonts/dejavu-sans-mono-fonts")]
font_choices = {"Body": ["Arial.ttf", "arial.ttf", "DejaVuSans.ttf"],
                "Bold": ["Arial Bold.ttf", "arialbd.ttf", "DejaVuSans-Bold.ttf"],
                "Italic": ["Arial Italic.ttf", "ariali.ttf", "DejaVuSans-Oblique.ttf"],
                "Mono": ["Courier New.ttf", "cour.ttf", "DejaVuSansMono.ttf"],
                "Math": ["Arial Unicode.ttf", "arialuni.ttf", "DejaVuSans.ttf", "Arial.ttf", "arial.ttf"]}
for role, filenames in font_choices.items():
    font = next((d / n for n in filenames for d in font_dirs if (d / n).is_file()), None)
    if font is None:
        parser.error(f"Missing {role} font. Supply --font-dir with one of {filenames}.")
    pdfmetrics.registerFont(TTFont(role, str(font)))
pdfmetrics.registerFontFamily('Body',normal='Body',bold='Bold',italic='Italic',boldItalic='Bold')
NAVY=colors.HexColor('#15334A'); TEAL=colors.HexColor('#087F8C'); BLUE=colors.HexColor('#DDECF3')
INK=colors.HexColor('#263746'); GRAY=colors.HexColor('#5E7181'); PALE=colors.HexColor('#F3F7FA')
RULE=colors.HexColor('#D8E2E8'); WHITE=colors.white
styles={
 'body':ParagraphStyle('body',fontName='Body',fontSize=10.3,leading=14.1,textColor=INK,spaceAfter=7),
 'small':ParagraphStyle('small',fontName='Body',fontSize=8.7,leading=12,textColor=GRAY,spaceAfter=6),
 'title':ParagraphStyle('title',fontName='Bold',fontSize=26,leading=30,textColor=NAVY,spaceAfter=13),
 'section':ParagraphStyle('section',fontName='Bold',fontSize=17.7,leading=22,textColor=NAVY,spaceAfter=12),
 'h2':ParagraphStyle('h2',fontName='Bold',fontSize=11.7,leading=15,textColor=TEAL,spaceBefore=5,spaceAfter=5),
 'table':ParagraphStyle('table',fontName='Body',fontSize=9.15,leading=12.0,textColor=INK),
 'thead':ParagraphStyle('thead',fontName='Bold',fontSize=9.1,leading=12,textColor=NAVY),
 'math':ParagraphStyle('math',fontName='Math',fontSize=11.2,leading=17,textColor=NAVY,spaceAfter=3),
 'code':ParagraphStyle('code',fontName='Mono',fontSize=8.5,leading=11.4,textColor=INK),
 'label':ParagraphStyle('label',fontName='Bold',fontSize=8.4,leading=11,textColor=TEAL,spaceAfter=6),
}
W=516
story=[]
def p(text,style='body'): return Paragraph(text,styles[style])
def add(text,style='body'): story.append(p(text,style))
def h(text): add(text,'h2')
def page(number,title,eyebrow=None):
 if story: story.append(PageBreak())
 add(eyebrow or f'LATENTOUTCOMES USER GUIDE  /  {number:02d}', 'label')
 add(title,'section' if number>1 else 'title')
def code(text):
 q=Preformatted(text.strip('\n'),styles['code'])
 t=Table([[q]],colWidths=[W]);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),PALE),('BOX',(0,0),(-1,-1),.5,RULE),('LEFTPADDING',(0,0),(-1,-1),11),('RIGHTPADDING',(0,0),(-1,-1),11),('TOPPADDING',(0,0),(-1,-1),8),('BOTTOMPADDING',(0,0),(-1,-1),8)]))
 story.extend([t,Spacer(1,10)])
def fmtmath(text):
 for token, replacement in [('Σj≥2','Σ<sub>j=2</sub><super>J</super>'),('mNSI','m<sub>NSI</sub>'),('mb','m<sub>b</sub>'),('mi','m<sub>i</sub>')]:
  text=text.replace(token,replacement)
 for stem in ['Y','W','φ','ν','λ','α','ε','β','q','s','v']:
  for idx in ['j','0','1','2','3','Z']:
   text=text.replace(stem+idx,stem+'<sub>'+idx+'</sub>')
 return text

def box(title,text,math=False):
 elements=[p(title,'h2'),p(fmtmath(text) if math else text,'math' if math else 'body')]
 t=Table([[elements]],colWidths=[W]);t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,-1),PALE),('LINEBEFORE',(0,0),(0,0),3,TEAL),('LEFTPADDING',(0,0),(-1,-1),12),('RIGHTPADDING',(0,0),(-1,-1),12),('TOPPADDING',(0,0),(-1,-1),4),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
 story.extend([t,Spacer(1,10)])
def table(headers,rows,widths):
 data=[[p(x,'thead') for x in headers]]+[[p(str(x),'table') for x in row] for row in rows]
 t=Table(data,colWidths=widths,hAlign='LEFT',repeatRows=1)
 t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),BLUE),('VALIGN',(0,0),(-1,-1),'TOP'),('LINEBELOW',(0,0),(-1,0),.7,RULE),('LINEBELOW',(0,1),(-1,-1),.35,RULE),('LEFTPADDING',(0,0),(-1,-1),8),('RIGHTPADDING',(0,0),(-1,-1),8),('TOPPADDING',(0,0),(-1,-1),5),('BOTTOMPADDING',(0,0),(-1,-1),5)]))
 story.extend([t,Spacer(1,10)])
def step(n,title,text):
 add(f'<font color="#087F8C"><b>{n}.</b></font> <b>{title}</b> {text}')
def footer(c,doc):
 c.saveState();c.setStrokeColor(RULE);c.setLineWidth(.5);c.line(48,46,564,46)
 c.setFont('Body',8);c.setFillColor(GRAY);c.drawString(48,32,f"LatentOutcomes {VERSION}")
 c.drawRightString(564,32,f'{doc.page}');c.restoreState()

# Paper-linked conceptual guide. Combined with the established layout helpers
# by build_guide.py; numerical output comes from paper-guide-examples.R.
import csv

PAPER='https://arxiv.org/pdf/2604.08681v4'
def sources(*references):
 links = [f'<link href="{PAPER}#page={n}" color="#087F8C">{label}</link>' for label, n in references]
 add('<b>Paper connection</b> &#8226; ' + ' &#8226; '.join(links), 'small')

def source(text, pdf_page):
 sources((text, pdf_page))

class Chain(Flowable):
 def __init__(self, labels, captions):
  Flowable.__init__(self); self.labels=labels; self.captions=captions
  self.width=W; self.height=87
 def draw(self):
  c=self.canv; gap=22; width=(W-gap*(len(self.labels)-1))/len(self.labels)
  for i,(label,caption) in enumerate(zip(self.labels,self.captions)):
   x=i*(width+gap)
   c.setFillColor(PALE);c.setStrokeColor(RULE);c.roundRect(x,9,width,71,5,fill=1,stroke=1)
   c.setFillColor(TEAL);c.setFont('Bold',11);c.drawCentredString(x+width/2,61,label)
   c.setFillColor(INK);c.setFont('Body',9)
   for k,line in enumerate(caption.split('|')):c.drawCentredString(x+width/2,43-12*k,line)
   if i<len(self.labels)-1:
    y=44;start=x+width+4;end=start+gap-8
    c.setStrokeColor(TEAL);c.setLineWidth(1.2);c.line(start,y,end,y)
    c.line(end-4,y+3,end,y);c.line(end-4,y-3,end,y)
def chain(labels,captions): story.extend([Chain(labels,captions),Spacer(1,9)])

rows=list(csv.DictReader((HERE/'paper-guide-results.csv').open()))
results={r['method']:r for r in rows}
spec=list(csv.DictReader((HERE/'paper-guide-specification.csv').open()))[0]
def num(r,k,digits=3):return f"{float(r[k]):.{digits}f}"
fit=results['NSI_nonparametric']
reg={r['term']: r for r in csv.DictReader((HERE/'paper-guide-regression.csv').open())}

page(1,'From the paper to the R package',f"LATENTOUTCOMES {VERSION} / A CONCEPTUAL USER GUIDE")
add('The paper asks how to estimate a treatment effect when the outcome of interest is unobserved, but several noisy measurements are available. This guide follows that question before introducing the package options.')
box('The central idea','Choose one measurement as the benchmark. Keep the treatment effect in its units. Use other measurements to improve precision when the assumptions permit it.')
sources(('Section 4.1, Assumption 2, p. 11',12), ('Section 6.1, Eq. (5), p. 15',16))
h('Three different objects')
chain(['Measurement model','Bridge function','Effect estimator'],
 ['How a latent outcome|generates measurements','How an indicator is|aligned to the benchmark','How NSI or GMM|estimates the effect'])
table(['Term','Question it answers'],[
 ('Measurement model','How does the unobserved construct relate to the observed indicators?'),
 ('Bridge, written φj','How can indicator Yj be transformed to have the benchmark\'s conditional mean?'),
 ('NSI or GMM','How should the information be combined to estimate the treatment effect and its uncertainty?')
],[132,384])
add('These objects are related, but not interchangeable. Default NSI fits observed bridge equations without estimating a complete latent measurement model.')
h('A useful starting fact')
add('Under the paper\'s benchmark normalization and randomization assumptions, the latent treatment effect equals the treatment effect on the benchmark Y1. Y1 alone therefore identifies the target. The other indicators aim to reduce sampling noise while preserving that target.')
h('How to read this guide')
add('Pages 2-3 explain the model and bridge; pages 4-6 explain first stages and NSI/GMM; pages 7-10 run examples and explain their output; pages 11-13 cover tests, extensions and paper references.')
add('Paper: Fu and Green, <i>Nonparametric Identification and Estimation of Causal Effects on Latent Outcomes</i>, arXiv:2604.08681v4, manuscript dated October 21, 2026. Paper references use printed page numbers. GMM pooling and the SEM first stage are package extensions, explained on pages 5-6.','small')

page(2,'What is a measurement model?')
add('Suppose treatment may change political trust. Trust itself is the <b>latent outcome</b>: it is not directly observed. Survey answers or other indicators are the <b>measurements</b>. The measurement model describes how those indicators depend on trust.')
table(['Notation','Meaning in the paper and this guide'],[
 ('Z','Observed treatment indicator: 1 for treated, 0 for control.'),
 ('η (eta)','Unobserved outcome of interest, expressed on the benchmark scale.'),
 ('Y1, Y2, Y3','Observed indicators of that outcome. Y1 is the chosen benchmark.'),
 ('τ (tau)','Average treatment effect: E[η(1) - η(0)].')
],[100,416])
h('The paper allows a general measurement system')
add('Assumption 1 says that, at a given latent value, treatment does not change the measurement process. For example, treatment should not change response styles in a way that changes an item even when trust stays the same. The paper does not require a particular linear equation or universal independence among all item errors.')
source('Section 2, Assumption 1 and Eq. (1), pp. 4-5',6)
h('A simple model we will use throughout this guide')
box('Illustration, not the paper\'s general restriction',
 'Y1 = η + ε1<br/>Y2 = 1 + 2η + ε2<br/>Y3 = 4 - η + ε3',math=True)
add('For this illustration, the errors are mutually independent, mean-zero noise, independent of η and treatment. Thus Y2 increases twice as fast as the latent outcome, while Y3 moves in the opposite direction. The errors make each observed response noisy.')
h('Why Y1 determines the units')
add('Assumption 2 sets <font face="Math">E[Y<sub>1</sub>(z) | η(z)] = η(z)</font> for each treatment arm z. In the example, the benchmark error has mean zero given η in both arms. Individual observations of Y1 still contain measurement noise.')
source('Section 4.1, Assumption 2, p. 11',12)
add('If the treatment effect is τ = 0.4, it means 0.4 benchmark units. Changing the benchmark can change the numerical target. Adding another auxiliary indicator should not redefine it when the normalization and bridge assumptions continue to hold.','small')

page(3,'What is a measurement bridge?')
add('A bridge is a function of an <b>observed indicator</b>. It aligns that indicator with the benchmark <b>in conditional expectation</b>. It is not an estimate of each person\'s exact latent outcome.')
box('The paper\'s definition, Eq. (3)',
 'E[φj(Yj) | η] = E[Y1 | η] = η',math=True)
source('Section 4.1, Eq. (3) and Figure 2, p. 12',13)
h('Apply this to the example')
table(['Indicator','Bridge to benchmark units','Mean change if τ = 0.4'],[
 ('Y1 = η + ε1','Y1 (the benchmark)','0.4'),
 ('Y2 = 1 + 2η + ε2','φ2(Y2) = (Y2 - 1) / 2','Raw Y2: 0.8; after bridge: 0.4'),
 ('Y3 = 4 - η + ε3','φ3(Y3) = 4 - Y3','Raw Y3: -0.4; after bridge: 0.4')
],[148,176,192])
add('For a person with η = 3, the indicators have conditional means 3, 7 and 1. After applying the bridges, all three conditional means are 3. Their realized values still contain noise. Averaging the raw measurements would mix different scales and directions.')
h('How can we fit a bridge when η is unobserved?')
add('We cannot fit the equation above directly because η is missing from real data. Proposition 3 connects it to an equation involving observed variables:')
box('The observed bridge equation',
 'E[Y1 - φj(Yj) | Wj] = 0',math=True)
add('Wj is the conditioning information supplied in <font face="Mono">instruments</font>. With three indicators, one possible choice is W2 = (Z, Y3) and W3 = (Z, Y2), as in our independent-error example. These variables must satisfy the paper\'s mean-independence and identification conditions; they are not automatically valid instruments.')
sources(('Section 5.2, Proposition 3, p. 14',15), ('Section 6.1, p. 15',16))
add('This is why bridge coefficients are fitted through instrumental-variable (IV) moments. An ordinary regression of Y1 on the noisy Y2 answers a different question and generally does not estimate φ2. A bridge is also not generally the inverse of a measurement equation; that simple calculation works in our linear conditional-mean example.','small')

page(4,'The two stages and their arguments')
add('The <b>first stage</b> learns how to align the auxiliary measurements with the benchmark. The <b>second stage</b> uses corrected information from those bridges to estimate an effect or regression coefficients.')
table(['Function','First stage','Second stage'],[
 ('estlatent_nsi()','Nonparametric bridges only.','The paper\'s joint NSI correction; target is the ATE.'),
 ('estlatent_gmm(), no mod','Nonparametric by default; optional SEM measurement syntax.','GMM combination of corrected ATE scores.'),
 ('estlatent_gmm(), with mod','The same nonparametric or SEM choices.','GMM for all coefficients of the specified latent regression.')
],[157,180,179])
h('Nonparametric is the default')
add('Categorical auxiliaries use all category indicators. Continuous auxiliaries use basis expansions, such as splines, fitted through the observed bridge moments. Basis dimensions and penalties are numerical tuning choices. The package no longer accepts custom bridge-formula lists or a separate linear first-stage mode.')
sources(('Section 6.4, Eq. (21), p. 20, for bridge fitting',21), ('Section 6.1, p. 15, for the target',16))
h('Two different kinds of model syntax')
code('''# FIRST stage: how eta is measured (GMM only)
measurement_models = "eta =~ 1*Y1 + Y2 + Y3"

# SECOND stage: how eta relates to treatment/covariates
mod = eta ~ Z + X_1 + X_2''')
add('<font face="Mono">=~</font> means “is measured by.” <font face="Mono">~</font> means “is regressed on.” The latent name eta is a label, not a column that the data must contain. These arguments answer different questions and may be used together.')
box('A practical choice','To reproduce the paper\'s NSI workflow, use estlatent_nsi with nonparametric bridges. To use GMM, omit measurement_models for the nonparametric first stage, or supply a SEM measurement string. Add mod only when you want regression coefficients rather than the default ATE.')
add('The first-stage string contains measurement equations only. Put eta ~ Z + X_1 + X_2 in mod, not in that string. The next page explains the measurement model; page 9 explains the regression.','small')

page(5,'What is “SEM for GMM”?')
add('<b>SEM</b> means <b>structural equation modeling</b>. Here the first stage uses its <b>measurement component</b>, fitted by <b>confirmatory factor analysis (CFA)</b>. CFA estimates how one unobserved outcome, η, is measured by the selected indicators.')
box('Measurement equations on the paper\'s scale',
 'Yj = αj + λj η + εj, with α1 = 0 and λ1 = 1',math=True)
table(['Quantity','Meaning'],[
 ('η (eta)','The latent outcome, in benchmark units.'),
 ('λj (loading)','Change in indicator j\'s mean for one latent unit; it can be negative.'),
 ('αj (intercept)','Indicator j\'s mean when benchmark-scale η = 0.'),
 ('εj (error)','The remaining measurement noise.')
],[130,386])
code('''measurement_models = "eta =~ 1*Y1 + Y2 + Y3"''')
add('<font face="Mono">1*Y1</font> fixes the benchmark loading to one. The other loadings and permitted intercept/variance parameters are estimated on the training rows. The package converts them to bridges on the benchmark scale.')
chain(['CFA on training rows','Convert to bridges','GMM second stage'],
 ['Estimate the|measurement parameters','Put each indicator|on benchmark units','Estimate the ATE or|regression coefficients'])
box('Bridge in this notation', 'φj(y) = (y - αj) / λj',math=True)
add('In the running example, α2 = 1, λ2 = 2, α3 = 4 and λ3 = -1. The bridges are (y - 1)/2 and 4 - y, as on page 3. Individual factor scores are never substituted for observed outcomes.')
h('Why the saved CFA intercepts may look different')
add('By default, lavaan centers its internal factor. If its saved intercepts are νj, the benchmark-scale intercepts are αj = νj - λjν1. Thus the same bridge is ν1 + (y - νj)/λj. The package reports these normalized intercepts as <font face="Mono">benchmark_intercepts</font>; <font face="Mono">intercepts</font> retains lavaan\'s internal values. This is a change of origin, not a different treatment effect.')
add('This optional first stage requires lavaan, a correctly specified continuous single-factor model and common calibration. A covariance model alone does not establish valid bridge conditioning. It is a package extension, not the NSI optimizer.','small')
sources(('Section 4.1, Assumption 2, p. 11',12), ('Eq. (3), p. 12',13))

page(6,'After bridges: NSI or GMM?')
add('With mod omitted, NSI and GMM target the same benchmark-scale ATE. They differ in how they use the bridge information. Here a <b>score</b> is one observation\'s contribution to an effect estimate; averaging scores estimates τ. It is not that person\'s estimated latent outcome.')
h('NSI: jointly learn corrections to the benchmark')
box('Paper Eq. (19), in the no-covariate case',
 'mNSI = mb + Σj≥2 vj(Wj){Y1 - φj(Yj)}',math=True)
add('The average of the benchmark contributions mb estimates the treatment-control difference in Y1. Each residual Y1 - φj(Yj) has conditional mean zero under the bridge restriction. NSI learns the correction functions vj <b>jointly</b> to reduce variance, subject to balance restrictions that account for bridge estimation.')
sources(('Section 6.4, Eqs. (19) and (21), p. 20',21), ('Eq. (22), p. 21',22))
h('GMM: combine several corrected estimates of the same effect')
add('<b>GMM</b> means <b>generalized method of moments</b>. The package makes one benchmark score and one corrected score per auxiliary. Their population means should all equal τ. It combines their sample means using scalar weights that account for their covariance.')
box('The package\'s auxiliary score',
 'sj = mb + {qj(Wj) - a(Z)}{Y1 - φj(Yj)}<br/>a(Z) = Z / π - (1 - Z) / (1 - π)',math=True)
add('π is the assignment probability. qj is an instrument-weight function learned to correct for estimating the bridge. The correction prevents the procedure from treating a fitted bridge as if it were known. GMM then pools these corrected scores with the benchmark score.')
table(['Choice','Meaning of the final weighting'],[
 ('NSI','Jointly fitted correction functions vj(Wj), which vary across observations.'),
 ('GMM','One scalar weight for each completed score column. Weights sum to one and may be negative.')
],[80,436])
add('The paper\'s Appendix B.7 explains representer debiasing and the relation qj = a + vj. The package\'s minimum-norm q construction followed by scalar GMM pooling is a separate implementation choice. “Efficient” GMM weighting refers to its selected score columns; it does not establish attainment of the paper\'s joint NSI efficiency bound.','small')
sources(('B.7, Eqs. (53)-(54), SI p. 17',51), ('Eqs. (55)-(56), SI p. 18',52), ('B.8, variance objective, SI p. 19',53))

page(7,'Run one example from start to finish')
add('This illustration generates the model on page 2. The true treatment effect is 0.4 benchmark units. It is not a reproduction of a simulation table in the paper.')
code('''library(LatentOutcomes)
set.seed(42)
n <- 1200
Z <- rbinom(n, 1, .5)
eta <- .4 * Z + rnorm(n)
dat <- data.frame(
  Z = Z,
  Y1 = eta + rnorm(n),
  Y2 = 1 + 2 * eta + rnorm(n),
  Y3 = 4 - eta + rnorm(n)
)''')
add('<b>η is known only because we generated the data.</b> It is not included in dat and is never supplied to the estimator. In your study, dat contains the observed measurements and treatment.')
h('Specify the benchmark, assignment and conditioning sets')
code('''W <- list(Y2 = c("Z", "Y3"), Y3 = c("Z", "Y2"))
common <- list(
  outcomes = c("Y1", "Y2", "Y3"), # benchmark first
  treatment = "Z", assignment_prob = .5,
  instruments = W, data = dat,
  n_folds = 3L, seed = 2026
)
fit <- do.call(estlatent_nsi, common)
summary(fit)
confint(fit)''')
add('The list common stores arguments reused on the next page. <font face="Mono">do.call(estlatent_nsi, common)</font> passes those named arguments to estlatent_nsi. No first-stage restriction is supplied here, so NSI uses its default nonparametric bridges.')
table(['Argument','Connection to the paper'],[
 ('outcomes, first entry','Y1 and the benchmark normalization, Assumption 2.'),
 ('instruments = W','Observed bridge conditioning sets Wj, Proposition 3.'),
 ('assignment_prob = .5','Known π in the randomized design, Eq. (4).'),
 ('n_folds, seed','Training/evaluation splits used for cross-fitting, Section 6.4.')
],[154,362])
add('In this simulated design the independent errors justify the conditional moment, and the continuous Gaussian indicators supply identifying variation. For study data, justify both mean independence and completeness for each proposed W before examining treatment estimates.','small')

page(8,'Use either GMM first stage')
add('Continue with dat and common from page 7. Both calls below estimate the same benchmark-scale ATE, using the known assignment probability stored in common.')
h('Default: nonparametric bridge fitting')
code('''gmm_nonparametric <- do.call(estlatent_gmm, common)
summary(gmm_nonparametric)
confint(gmm_nonparametric)''')
add('The bridges are estimated from the observed moment equations, using categorical or continuous bases as appropriate. No latent factor model is imposed by this call.')
h('Optional: a SEM measurement model')
code('''# Once, if needed: install.packages("lavaan")
gmm_sem <- do.call(estlatent_gmm,
  c(common, list(
    measurement_models = "eta =~ 1*Y1 + Y2 + Y3"
  )))
summary(gmm_sem)
gmm_sem$measurement_fits[[1]]$loadings
gmm_sem$measurement_fits[[1]]$benchmark_intercepts''')
add('This follows the CFA → bridges → GMM sequence on page 5. The name eta denotes the latent outcome. The first training fold estimates loadings near 2 and -1 for Y2 and Y3; the first loading is fixed at one.')
h('What stays the same across these calls')
add('The benchmark, instrument sets, folds, treatment target and known assignment probability remain the same. Both GMM fits correct for bridge estimation before combining their held-out scores. They need not give identical estimates or standard errors in one sample.')
box('First stage versus second stage','measurement_models changes how the bridges are obtained. mod changes what the final GMM regression estimates. With mod omitted, the target remains the ATE, whether the first stage is nonparametric or SEM.')
add('The following page adds a second-stage regression. It uses a separate simulated dataset containing X_1 and X_2, and deliberately omits assignment_prob because projection coefficients do not require propensity weighting.','small')

page(9,'Specify the second-stage regression')
add('In <font face="Mono">estlatent_gmm()</font>, <font face="Mono">mod = eta ~ Z + X_1 + X_2</font> fits an intercept and coefficients on treatment and the two covariates. Use <font face="Mono">~</font> in R, not an equals sign. The formula <font face="Mono">~ Z + X_1 + X_2</font> is equivalent.')
box('What the coefficients describe','η = β0 + βZ Z + β1 X<sub>1</sub> + β2 X<sub>2</sub> + r, with E[D r] = 0<br/>D = (1, Z, X<sub>1</sub>, X<sub>2</sub>)′',math=True)
add('The target is the linear projection of benchmark-scale η on D. If E[η | D] is linear in D, these coefficients also describe the conditional mean. The benchmark must satisfy E[D(Y1 - η)] = 0 to link the observed regression to this latent target.')
code('''set.seed(20261130)
X_1 <- rnorm(n); X_2 <- rnorm(n); Z <- rbinom(n, 1, .5)
eta <- .4*Z + .5*X_1 - .3*X_2 + rnorm(n)
regdata <- data.frame(Z, X_1, X_2,
  Y1 = eta + rnorm(n), Y2 = 1 + 2*eta + rnorm(n),
  Y3 = 4 - eta + rnorm(n))
reg_fit <- estlatent_gmm(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  covariates = c("X_1", "X_2"), data = regdata,
  instruments = list(Y2 = c("Z", "X_1", "X_2", "Y3"),
                     Y3 = c("Z", "X_1", "X_2", "Y2")),
  mod = eta ~ Z + X_1 + X_2,
  measurement_models = "eta =~ 1*Y1 + Y2 + Y3",
  n_folds = 3L, seed = 2026
)
summary(reg_fit)
coef(reg_fit); vcov(reg_fit); confint(reg_fit)''')
add('Omit measurement_models to use nonparametric bridges with this same regression. Each instrument set must contain treatment and every declared covariate. Holding the data, instruments, folds and tuning fixed, changing only mod leaves the bridges and SEM loadings fixed. The bridge equations still require validity conditional on the covariates.')
add('<b>Omit assignment_prob, propensity_control and regression_control when mod is supplied.</b> Those arguments configure the ATE workflow and are rejected in regression mode. The regression standard error uses the full corrected GMM moments and the estimated regression design, not a naive regression of fitted bridge values.')
add(f"In this randomized additive example, the true treatment coefficient and the ATE both equal 0.4. The SEM-GMM fit gives {num(reg['Z'],'estimate')} (SE {num(reg['Z'],'se')}) for Z. With interactions or varying assignment probabilities, the formula determines how to interpret the treatment coefficient.",'small')

page(10,'Read the estimate and its standard error')
add('These are the actual results of <font face="Mono">summary(fit)</font> for the default NSI call on page 7.')
table(['Output','Observed value','Interpretation'],[
 ('Estimate',num(fit,'estimate'),'Estimated ATE in benchmark Y1 units.'),
 ('Std. Error',num(fit,'se'),'Estimated sampling uncertainty of the completed estimator.'),
 ('95% interval',f"[{num(fit,'lower')}, {num(fit,'upper')}]",
  'Pointwise confidence interval under the inference conditions.'),
 ('Benchmark estimate / SE',f"{num(fit,'benchmark')} / {num(fit,'benchmark_se')}",
  'Comparison using Y1 and the same outer folds.'),
 ('True simulated effect','0.400','Known here because we generated the example.')
],[131,105,280])
add('The estimate need not equal 0.4 in one sample. The lower SE relative to the benchmark is an observed precision gain in this sample, not a guarantee for every measurement system.')
h('Why the first stage matters for the SE')
chain(['Training rows','Held-out rows','Final inference'],
 ['Fit bridges and score|corrections; CFA if used','Compute the full|corrected contribution','Pool or average scores;|compute their variance'])
add('Bridge and score-correction functions are fitted without the observation being evaluated. This is <b>cross-fitting</b>. CFA loadings and intercepts also use training rows only. In ATE mode, GMM then estimates its scalar pooling weights from the covariance of the held-out score columns. Both estimators use full corrected contributions for uncertainty.')
box('Paper Eq. (26), for independent observations',
 'τ̂ = mean(mi)<br/>SE(τ̂) = √{ mean[(mi - τ̂)²] / n }',math=True)
source('Section 6.4, Theorem 2 and Eqs. (23)-(26), pp. 20-21',22)
add('Cross-fitting is a procedure, not proof that the assumptions hold. The theorem also requires suitable bridge bias and whole-score convergence. Clustered observations use a cluster-summed covariance and a t reference instead of the independent-row formula above.')
h('Standard R methods')
code('''summary(fit)$coefficients # numeric results
confint(fit, level = .95) # confidence interval
fit$diagnostics$folds     # fitting status or fallback''')
add('The coefficient p-value tests a zero treatment effect. It is not a test that the measurement model or bridge restrictions are valid.','small')

page(11,'What can a specification test tell you?')
add('Three questions should be kept separate: whether treatment changes the latent outcome, whether the measurement assumptions are plausible, and whether selected observed bridge moments fit the data.')
table(['Question','Where it is addressed'],[
 ('Is the ATE zero?','The estimate, SE and coefficient p-value from summary(fit).'),
 ('Are the measurement system and instruments valid?','Scientific arguments plus the paper\'s Assumption 1 and Proposition 3. Software cannot certify these.'),
 ('Can a prespecified bridge family satisfy the tested moments?','The separate nsi_spec_test() function.')
],[220,296])
h('Test a linear bridge family in the running example')
code('''check <- nsi_spec_test(
  c("Y1", "Y2", "Y3"), "Z",
  instruments = W, data = dat,
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L)
)
summary(check)
check$joint''')
add('The null is that coefficients exist in these prespecified bridge spans that satisfy the tested instrument moments. The test refits the bridge system for that purpose. It does not test the already tuned NSI estimate or the full CFA model.')
box('Result for this dataset',
 f"Joint statistic = {num(spec,'statistic')}; degrees of freedom = {int(float(spec['df']))}; p-value = {num(spec,'p_value')}. The selected moments are not rejected at the 5% level.")
add('Non-rejection does not prove the latent measurement model, completeness or instrument validity. Rejection can reflect a misspecified bridge span, invalid conditioning information, or failure of the test\'s regularity conditions. Exactly identified or numerically unsupported tests report “not_testable”.')
add('All reported specification p-values are unadjusted. Select dictionaries before looking at results; treating an adaptively chosen dictionary as fixed would change the interpretation.')
h('The SEM fit and bridge validity are also different')
add('A CFA can fit a covariance structure without establishing the conditional-mean restrictions needed by the bridges. The package rejects declared residual correlations that conflict with selected measurement instruments, but the remaining assumptions still need justification.')
add('The specification test is a package extension; see help("nsi_spec_test") for its precise null and regularity conditions.','small')

page(12,'Extensions and limits, after the basic workflow')
h('Pre-treatment covariates, probabilities and clusters')
table(['Option','What changes / what must be supplied'],[
 ('covariates = "X"','Adjust for pre-treatment X. Conditional bridges require every Wj to include all supplied X.'),
 ('calibration = "covariate_dependent"','Allow nonparametric φj(Yj, X), using a joint basis in the auxiliary and covariates. Not available with SEM.'),
 ('bridge_mode = "adjustment_only"','NSI can adjust precision while retaining the original bridge conditioning sets. Requires known probabilities and common calibration.'),
 ('assignment_prob = "estimate"','ATE mode only: fit probabilities inside training samples. Conditional bridges, overlap and extra nuisance-rate conditions remain necessary.'),
 ('cluster = "cluster_id"','Keep clusters intact in built-in folds; use cluster-summed covariance and t intervals. Requires sufficiently many independent clusters.')
],[190,326])
add('These are options for data containing the appropriate covariate and cluster columns; the simple dataset on page 7 does not contain them. Use known assignment probabilities when the experimental design supplies them.')
sources(('Section 6.5, p. 22',23), ('Appendix C.4, SI pp. 21-22',55), ('Appendix C.5, SI pp. 23-24',57))
h('Keep the roles of the two models separate')
add('For NSI, covariates = \"X\" adjusts the marginal ATE. For GMM, mod = eta ~ Z + X requests the intercept and slopes. Each regression coefficient has its own sampling error. A GMM treatment coefficient and a covariate-adjusted NSI ATE can target different quantities.')
add('SEM is limited to an identified continuous single-factor measurement model with common calibration. Fixed/equal loadings and compatible residual correlations are supported. Ordinal models, multiple factors and structural regressions inside the measurement string are outside this implementation; put the regression in mod.')
h('What has been checked')
add('Validation compares estimates and covariance matrices with independent IV/GMM calculations, including clusters and training-fold isolation. Earlier work reproduced 400 selected paper simulation fits. The new regression checks and a limited simulation are recorded separately in validation/gmm-regression. They do not reproduce a paper table or guarantee calibration in every design.')
add(f'The examples in this guide were executed on LatentOutcomes {VERSION}. Full validation scope and all retained results are in the repository\'s REVIEW.md and validation directories. A plausible study design, valid bridge restrictions and appropriate rates are still needed for interpretation.','small')

page(13,'Find the matching part of the paper')
add('Read the paper alongside the package using this map. “SI” denotes the supplementary appendix\'s printed page numbers.')
table(['What you want to understand','Paper location'],[
 ('Measurement system; what is η?','Section 2, Assumption 1 / Eq. (1), pp. 4-5'),
 ('Benchmark scale','Section 4.1, Assumption 2, p. 11'),
 ('Definition of a bridge','Section 4.1, Eq. (3) / Figure 2, p. 12'),
 ('Why instruments identify the bridge','Section 5.2, Proposition 3, p. 14'),
 ('Why the target equals the Y1 ATE','Section 6.1, Eqs. (4)-(6), p. 15'),
 ('NSI bridge and correction fitting','Section 6.4, Eqs. (19), (21)-(22), pp. 20-21'),
 ('Cross-fitting and standard errors','Section 6.4, Theorem 2 / Eq. (26), pp. 20-21'),
 ('Representer connection to GMM','Appendix B.7-B.8, Eqs. (53)-(56), SI pp. 17-19'),
 ('Covariates and estimated assignment','Section 6.5, p. 22; Appendix C.4-C.5, SI pp. 21-24')
],[230,286])
add('estlatent_nsi uses the joint program in Eq. (22) with nonparametric bridges. <b>Package extensions</b> include scalar ATE GMM, second-stage regression GMM and the CFA-to-bridge pipeline, plus cluster handling and the separate specification-test interface. The regression formula is not a claim that the paper imposes a linear latent outcome model.','small')
h('Install the version used in this guide')
code(f'''# Place the source archive in the current working directory.
install.packages("LatentOutcomes_{VERSION}.tar.gz",
                 repos = NULL, type = "source")
library(LatentOutcomes)
packageVersion("LatentOutcomes")
help("estlatent_gmm")
system.file("examples", "paper-guide.R", package = "LatentOutcomes")''')
add('For installation from GitHub, follow the README and check the installed version against the footer. Install the optional lavaan package to run the SEM examples. Use help("estlatent_nsi") and help("measurement_models") for the two first-stage workflows.','small')
h('Sources and scope')
add(f'<link href="{PAPER}" color="#087F8C">Fu and Green (2026), arXiv:2604.08681v4</link>, manuscript dated October 21, 2026. The paper\'s main model and estimator are explained on pages 1-3, 6-7 and 10 of this guide. No new paper-table replication is claimed by the illustrative dataset.','small')
add('<link href="https://lavaan.ugent.be/tutorial/cfa.html" color="#087F8C">Official lavaan CFA tutorial</link> explains the factor-definition syntax. The allowed SEM subset and the conversion to bridges are defined by LatentOutcomes, as described on page 5.','small')

doc=SimpleDocTemplate(str(OUT),pagesize=(612,792),rightMargin=48,leftMargin=48,
 topMargin=46,bottomMargin=59,title='LatentOutcomes: from the paper to the R package',
 author='LatentOutcomes documentation',subject='Measurement models, bridges, SEM and NSI/GMM explained with paper references')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
print(OUT)
