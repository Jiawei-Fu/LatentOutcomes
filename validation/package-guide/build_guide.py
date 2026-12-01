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
import tempfile
from reportlab import rl_config
rl_config.invariant = True

PACKAGE = Path(__file__).resolve().parents[2]
parser = argparse.ArgumentParser(description="Build the previous, generated LatentOutcomes PDF guide")
parser.add_argument("data_dir", type=Path, help="results from run-examples.R")
parser.add_argument("--output", type=Path, default=Path(tempfile.gettempdir()) / "LatentOutcomes-legacy-guide.pdf")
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

page(1,'A tutorial for latent outcomes',f"LATENTOUTCOMES {VERSION} / THEORY, EXAMPLE, AND R CODE")
add('Treatment can change an outcome that we cannot observe directly. We may instead observe several noisy indicators. This tutorial works through one small model by hand, then fits that model using LatentOutcomes.')
box('The running question','Suppose a randomized treatment changes political trust, denoted η. We observe three survey measures Y1, Y2 and Y3. What is the average effect on trust, and can the extra measures make the estimate more precise?')
h('Follow the example')
table(['Pages','What you will do'],[
 ('2-3','Define the latent effect and put indicators with different units on one scale.'),
 ('4','Use observed treatment and other indicators to learn a bridge without observing η.'),
 ('5-6','See how NSI combines bridges and how cross-fitting produces uncertainty.'),
 ('7-11','Create data, fit NSI and GMM, read summary output, and specify a regression.'),
 ('12-15','Test observable restrictions, adapt the workflow, and find the matching paper sections.')
],[65,451])
h('Three ideas to keep in view')
chain(['Measurement','Bridge','Effect'],[
 'An indicator responds|to the latent outcome',
 'An observed function puts|it on a common scale',
 'NSI or GMM uses the|corrected information'])
add('The paper develops the benchmark-scale latent effect, measurement bridges, and the nonparametric scaled index (NSI). The package also offers GMM pooling, an optional SEM first stage, regression GMM, and a specification test. Those options are introduced after the paper-based example.')
sources(('Section 2, target effect, printed p. 5',6), ('Section 4.1, benchmark and bridges, printed pp. 11-12',12))
add(f'Fu and Green, <i>Nonparametric Identification and Estimation of Causal Effects on Latent Outcomes</i>, arXiv:2604.08681v4. Paper links in this guide open the cited PDF page. The data below are a teaching example, not the paper\'s simulation table.','small')

page(2,'Step 1: define the effect and its units')
add('Let Z be randomized treatment, with Z=1 for treated participants. Let η(z) be the latent trust each person would have under treatment level z. The paper targets the average latent treatment effect:')
box('Target from Section 3','τ = E[η(1) - η(0)]',math=True)
add('The units of η need an anchor. The paper uses the first observed outcome, Y1, as that anchor. Its normalization says that, at a given latent value, Y1 has that value on average in either treatment arm:')
box('Benchmark normalization, Assumption 2','E[Y1(z) | η(z)] = η(z), for z = 0, 1',math=True)
add('Y1 can still be noisy for a particular person. Randomization and this normalization imply that the difference in arm means of Y1 equals τ. The other measurements can contribute information while keeping that benchmark-scale target.')
sources(('Section 4.1, Assumption 2, printed p. 11',12), ('Section 6.1, Eq. (5), printed p. 15',16))
h('Our teaching measurement model')
box('Three noisy measurements of the same η',
 'Y1 = η + ε1<br/>Y2 = 1 + 2η + ε2<br/>Y3 = 4 - η + ε3',math=True)
add('Assume the errors are mean zero and independent of η, treatment, and one another. Y2 rises two units for one unit of η, and Y3 falls one unit. The paper allows more general measurement systems. Its measurement invariance assumption requires that treatment does not directly alter an item response after conditioning on η.')
source('Section 2, Assumption 1 and Eq. (1), printed pp. 4-5',6)
h('Check the population means')
table(['Arm','Mean η','Mean Y1','Mean Y2','Mean Y3'],[
 ('Z = 0','0','0','1','4'),
 ('Z = 1','0.4','0.4','1.8','3.6'),
 ('Treated minus control','0.4','0.4','0.8','-0.4')
],[121,90,90,105,110])
add('The latent effect is 0.4 benchmark units. The raw Y2 and Y3 differences have other sizes and even different signs. We need to align the indicators before using them together.','small')
add('For example, the raw average (Y1+Y2)/2 has treatment difference (0.4+0.8)/2=0.6. That differs from the latent effect 0.4. Its two components must first be put on the same scale.')

page(3,'Step 2: build a bridge by hand')
add('A measurement bridge φj turns auxiliary Yj into a quantity whose conditional mean agrees with the benchmark at each latent value. The paper defines it by:')
box('Bridge definition, Eq. (3)','E[φj(Yj) | η] = E[Y1 | η] = η',math=True)
add('For our linear example, subtract an item intercept and divide by its loading. We obtain:')
table(['Indicator model','Bridge','Why it works'],[
 ('Y2 = 1 + 2η + ε2','φ2(y) = (y - 1) / 2','E[φ2(Y2) | η] = η'),
 ('Y3 = 4 - η + ε3','φ3(y) = 4 - y','E[φ3(Y3) | η] = η')
],[163,159,194])
add('If η=3, the expected values of Y1, Y2 and Y3 are 3, 7 and 1. The bridge transforms 7 to (7-1)/2=3 and 1 to 4-1=3. For actual people, transformed values still have measurement noise.')
h('The same arithmetic for a treatment effect')
table(['Quantity','Control mean','Treated mean','Difference'],[
 ('Y1','0','0.4','0.4'),
 ('φ2(Y2)','(1-1)/2 = 0','(1.8-1)/2 = 0.4','0.4'),
 ('φ3(Y3)','4-4 = 0','4-3.6 = 0.4','0.4')
],[121,130,147,118])
add('This is a population calculation. A finite sample will not give exactly equal means. The package estimates bridge functions from observed data and accounts for that estimation in its reported standard errors.')
add('After calibration, (Y1+φ2(Y2))/2 has population treatment difference 0.4. This simple average explains comparability; the paper\'s NSI uses jointly optimized residual corrections instead.')
sources(('Section 4.1, Eq. (3), printed p. 12',13), ('Section 5.1, linear bridge example, printed p. 14',15))
box('Bridge versus measurement model','The equations on page 2 describe how η generates the indicators. The bridge is an observed function used to align their conditional means. We can estimate a bridge without estimating every part of the latent measurement system.')

page(4,'Step 3: learn a bridge without seeing η')
add('Real data contain Y1, Y2, Y3 and Z, but η is hidden. The defining bridge equation on page 3 cannot be fitted by conditioning on η. Under suitable measurement restrictions, the paper replaces it with an equation involving observed conditioning variables Wj:')
box('Observable bridge equation, Proposition 3','E[Y1 - φj(Yj) | Wj] = 0',math=True)
add('For the Y2 bridge, the package default is W2=(Z,Y3). For Y3 it is W3=(Z,Y2). A pretreatment covariate X enters these sets when a conditional bridge uses X. These variables are candidates. Their validity depends on the scientific measurement model.')
sources(('Section 5.2, Proposition 3, printed p. 14',15), ('Section 6.1, observed bridge restriction, printed p. 15',16))
h('Why the equations can determine a bridge')
add('As a small identification illustration, imagine a binary auxiliary Y2 and a binary conditioning variable W. Suppose the probability that Y2=1 is 0.2 when W=0 and 0.8 when W=1. Suppose the corresponding conditional means of Y1 are 1.2 and 1.8. The bridge values φ2(0) and φ2(1) must solve:')
box('A two-cell worked example',
 '0.8φ2(0) + 0.2φ2(1) = 1.2<br/>0.2φ2(0) + 0.8φ2(1) = 1.8',math=True)
add('Solving gives φ2(0)=1 and φ2(1)=2. If both W groups had the same distribution of Y2, the two rows would repeat and the bridge values could not be distinguished.')
h('Two requirements with different jobs')
table(['Requirement','Role in the argument'],[
 ('A bridge exists','Some φj has the latent conditional mean required on page 3.'),
 ('The observed bridge is identified','Different functions of Yj must lead to different conditional means given Wj. Proposition 3 uses a completeness condition for this.')
],[165,351])
add('The paper gives a separate sufficient completeness condition for existence in Section 5.1. Neither observed finite-matrix rank nor the package\'s automatic type choice proves population completeness.','small')
sources(('Section 5.1, bridge existence, printed pp. 13-14',14), ('Section 5.2, completeness for identification, printed p. 14',15))

page(5,'Step 4: use the bridges to improve precision')
add('Under randomization and the benchmark normalization, the treatment difference in Y1 already targets τ. The paper asks whether bridge information can reduce its sampling variation.')
box('A simple benchmark score when assignment probability is π',
 'a(Z)Y1, where a(Z) = Z/π - (1-Z)/(1-π)',math=True)
add('At π=0.5, a treated observation contributes 2Y1 and a control observation contributes -2Y1 to the sample average. Its expectation is the treated-control difference in Y1. The paper\'s augmented benchmark score m_b uses treatment-arm means to improve finite-sample stability.')
h('A residual with conditional mean zero')
add('With a valid bridge, Y1-φj(Yj) has mean zero within groups defined by Wj. Multiplying this residual by a suitable function of Wj can change variance without changing the target mean. NSI chooses the correction functions jointly:')
box('Paper NSI score, Eq. (19)',
 'mNSI = mb + Σj≥2 vj(Wj){Y1 - φj(Yj)}',math=True)
add('Here mb is the benchmark contribution, and vj is learned from the data. In the page 2 example, the Y2 residual is ε1-ε2/2. If it tracks noise in the benchmark contribution, a correction can remove some of that noise. The optimal correction depends on all indicators together.')
add('The fitted correction functions are also balanced against the bridge functions used in estimation. This accounts for learning the bridges from the same study rather than treating them as known.')
sources(('Section 6.4, Eq. (19), printed p. 20',21), ('Theorem 1, printed p. 18',19))
h('What the efficiency result says')
add('Theorem 1 characterizes the best attainable variance within the paper\'s correction class. The variance gain can be zero if an auxiliary supplies no useful extra information. The fitted estimator can also use a zero correction when a bridge is unstable.')
source('Corollary 3, printed p. 19',20)
add('The bridge equation must be justified for each Wj. Adding more observed variables can change that restriction, so choose conditioning sets with the measurement process in mind.','small')

page(6,'Step 5: fit on separate rows and quantify uncertainty')
add('The bridge and correction functions must be estimated. To keep each evaluated observation out of its own nuisance fit, the package uses cross-fitting.')
chain(['Training rows','Held-out rows','Final estimate'],[
 'Learn bridges and|score corrections',
 'Compute a corrected|contribution for each row',
 'Average contributions|and estimate uncertainty'])
add('Within each fold, only training rows are used for the bridge and nuisance fits. The held-out rows produce the contributions that are averaged across folds. For independent observations, the reported standard error uses the dispersion of these full corrected contributions.')
box('Mean and standard error, paper Eq. (26)',
 'τ̂ = mean(mi)<br/>SE(τ̂) = √{mean[(mi - τ̂)²]/n}',math=True)
sources(('Section 6.4, Eqs. (23)-(26) and Theorem 2, printed pp. 20-21',22))
add('The theorem also needs valid bridges, identification, suitable bridge bias and convergence of the completed scores. For independent clusters, the package sums contributions by cluster and uses cluster-based inference.')
h('From theory to the package')
table(['What the package fits','Function or argument'],[
 ('Paper NSI correction with nonparametric bridges','estlatent_nsi()'),
 ('GMM pooling of corrected ATE scores','estlatent_gmm()'),
 ('Optional one-factor SEM measurement first stage','estlatent_gmm(measurement_models = ...)'),
 ('Latent regression coefficients in the second stage','estlatent_gmm(mod = eta ~ Z + X)'),
 ('Tests of prespecified observed bridge moments','nsi_spec_test()')
],[308,208])
add('GMM pooling, the SEM pipeline, regression GMM and the specification-test interface are package extensions. The next pages run the example and distinguish their inputs and outputs.','small')

page(7,'Step 6: create the observed dataset')
add('We now simulate the three-indicator model from page 2. Its true latent effect is 0.4. This is a teaching example, separate from the paper\'s simulation table. In a study, only the observed columns inside dat would be available.')
h('Install and load')
code('''install.packages("devtools")  # once, if needed
devtools::install_github("Jiawei-Fu/LatentOutcomes")
library(LatentOutcomes)''')
h('Generate one reproducible dataset')
code('''set.seed(42)
n <- 1200L
Z <- rbinom(n, 1, .5)
eta <- .4 * Z + rnorm(n)
dat <- data.frame(
  Z = Z,
  Y1 = eta + rnorm(n),
  Y2 = 1 + 2 * eta + rnorm(n),
  Y3 = 4 - eta + rnorm(n)
)
head(dat)''')
add('The line defining eta creates the truth for this simulation. We leave eta out of dat. The package receives only Z and the three observed measurements.')
h('Know what each input represents')
table(['Input','Meaning'],[
 ('outcomes = c("Y1","Y2","Y3")','The first entry is the benchmark. Y2 and Y3 are auxiliary measurements.'),
 ('treatment = "Z"','The 0/1 randomized treatment column.'),
 ('data = dat','The observed rows used for fitting and held-out evaluation.'),
 ('assignment_prob = .5','The known treatment assignment probability in this design.')
],[225,291])
add('The default instruments for Y2 are (Z,Y3), and those for Y3 are (Z,Y2). Validity of these conditioning sets follows from the independent-error model used to generate this example. A study needs its own justification.')
sources(('Section 4.1, benchmark, printed p. 11',12), ('Section 6.1, observed bridge equation, printed p. 15',16))

page(8,'Step 7: fit NSI and read the result')
add('NSI fits nonparametric bridges and chooses its correction functions jointly. Supply the known assignment probability in this example so the code reflects the randomized design.')
code('''fit <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"),
  treatment = "Z", data = dat,
  assignment_prob = .5,
  n_folds = 3L, seed = 2026
)
summary(fit)
confint(fit)
fit$benchmark
fit$diagnostics$folds''')
table(['Result from this dataset','Value','What it means'],[
 ('NSI estimate',num(fit,'estimate'),'Estimated ATE in benchmark Y1 units.'),
 ('Standard error',num(fit,'se'),'Estimated sampling uncertainty.'),
 ('95% confidence interval',f"[{num(fit,'lower')}, {num(fit,'upper')}]",'Interval under the stated inference conditions.'),
 ('Benchmark-only estimate / SE',f"{num(fit,'benchmark')} / {num(fit,'benchmark_se')}",'Comparison using Y1 alone and the same folds.'),
 ('True effect in this simulation','0.400','Known because we generated eta.')
],[184,122,210])
add('The estimate need not equal the simulated truth in one dataset. Here the auxiliaries reduce the estimated standard error relative to Y1 alone. The paper\'s efficiency result allows a gain, but does not guarantee it in every dataset.')
h('Check the fitting status')
add('The fold table reports whether each training fit succeeded, used a zero correction, or fell back to the benchmark. A fallback means that fold contributes the benchmark estimate. For this example all three folds report ok.')
h('Standard R methods')
code('''coef(fit)
vcov(fit)
summary(fit)$coefficients
confint(fit, level = .95)''')
sources(('Section 6.4, estimator and inference, printed pp. 20-21',21), ('Corollary 3, possible precision gain, printed p. 19',20))

page(9,'Step 8: compare nonparametric GMM')
add('GMM is a package extension that pools a benchmark effect score with corrected effect scores from the auxiliaries. Each score estimates the same benchmark-scale ATE under its bridge restrictions. The package estimates one weight per completed score using their covariance.')
code('''gmm_nonparametric <- estlatent_gmm(
  outcomes = c("Y1", "Y2", "Y3"),
  treatment = "Z", data = dat,
  assignment_prob = .5,
  n_folds = 3L, seed = 2026
)
summary(gmm_nonparametric)
confint(gmm_nonparametric)''')
table(['Estimator','Estimate','Standard error','First stage'],[
 ('NSI',num(fit,'estimate'),num(fit,'se'),'Nonparametric bridges'),
 ('GMM',num(results['GMM_nonparametric'],'estimate'),num(results['GMM_nonparametric'],'se'),'Nonparametric bridges')
],[91,85,107,233])
add('The first stage uses the same observed bridge equations in both calls. Their second stages combine the corrected information differently, so their sample estimates and standard errors can differ.')
h('What changes if the assignment probability is unknown?')
add('For ATE estimation, assignment_prob defaults to "estimate". With no covariates, the package uses each training fold\'s treated fraction. With pretreatment covariates, it fits a treatment model using training rows. The current example supplies .5 because its randomization probability is known.')
h('A useful diagnostic')
code('''gmm_nonparametric$diagnostics$folds
gmm_nonparametric$settings$measurement_types''')
add('The selected measurement types and fold statuses are saved in the fit. Both estimators accept continuous and categorical auxiliary bridges. GMM also accepts a SEM measurement first stage, shown next.')
sources(('Section 6.4, paper NSI comparison, printed p. 20',21), ('Appendix B.7, representer connection, SI printed p. 17',51))
add('The package\'s scalar GMM pooling is an extension. Its efficient weighting is defined among the completed score columns and is distinct from the paper\'s joint NSI efficiency statement.','small')

page(10,'Step 9: try the SEM measurement first stage')
add('SEM means structural equation modeling. Here its measurement component is a one-factor confirmatory factor analysis of Y1, Y2 and Y3. It estimates indicator intercepts and loadings on training rows, then converts them into benchmark-scale bridges for GMM.')
box('Measurement equations in our example',
 'Yj = αj + λjη + εj, with α1 = 0 and λ1 = 1',math=True)
add('The lavaan symbol =~ defines which indicators measure η. The 1*Y1 term fixes the benchmark loading to one. This is first-stage measurement syntax.')
code('''# Once, if needed: install.packages("lavaan")
gmm_sem <- estlatent_gmm(
  outcomes = c("Y1", "Y2", "Y3"),
  treatment = "Z", data = dat,
  assignment_prob = .5,
  measurement_models = "eta =~ 1*Y1 + Y2 + Y3",
  n_folds = 3L, seed = 2026
)
summary(gmm_sem)
gmm_sem$measurement_fits[[1]]$loadings
gmm_sem$measurement_fits[[1]]$benchmark_intercepts''')
box('Bridge implied by an affine measurement equation',
 'φj(y) = (y - αj)/λj',math=True)
add('In the data-generating model, α2=1 and λ2=2, so a response y=7 maps to (7-1)/2=3 benchmark units. For Y3, α3=4 and λ3=-1, so y=1 maps to 3. The fitted loadings and intercepts vary by training fold.')
table(['GMM first stage','Estimate','Standard error'],[
 ('Nonparametric',num(results['GMM_nonparametric'],'estimate'),num(results['GMM_nonparametric'],'se')),
 ('SEM',num(results['GMM_SEM'],'estimate'),num(results['GMM_SEM'],'se'))
],[245,130,141])
add('The SEM option needs an identified continuous single-factor measurement model and common calibration. If auto classifies a numeric auxiliary as categorical, specify continuous when the scale and SEM assumptions support that choice.')
sources(('Section 4.1, bridge definition, printed p. 12',13), ('Section 5.1, linear bridge, printed p. 14',15))
add('The CFA-to-GMM pipeline is a package extension. A fitted CFA alone does not establish the observed bridge restrictions for the chosen instruments.','small')

page(11,'Step 10: specify a latent regression')
add('The previous calls estimate one ATE. The package also accepts a GMM second-stage model for several coefficients. The R formula below asks for the linear projection of η on treatment and two pretreatment covariates.')
box('Second-stage target',
 'η = β0 + βZ Z + β1 X1 + β2 X2 + r, with E[D r] = 0',math=True)
add('The benchmark normalization links this latent projection to observed Y1 moments when E[D(Y1-η)]=0. The coefficient on Z has the interpretation given by the specified model and randomization design.')
code('''set.seed(20261130)
n <- 1200L
X_1 <- rnorm(n); X_2 <- rnorm(n)
Z <- rbinom(n, 1, .5)
eta <- .4*Z + .5*X_1 - .3*X_2 + rnorm(n)
regdata <- data.frame(Z, X_1, X_2,
  Y1 = eta + rnorm(n), Y2 = 1 + 2*eta + rnorm(n),
  Y3 = 4 - eta + rnorm(n))
reg_fit <- estlatent_gmm(
  outcomes = c("Y1", "Y2", "Y3"), treatment = "Z",
  covariates = c("X_1", "X_2"), data = regdata,
  mod = eta ~ Z + X_1 + X_2,
  measurement_models = "eta =~ 1*Y1 + Y2 + Y3",
  n_folds = 3L, seed = 2026
)
summary(reg_fit)
confint(reg_fit, parm = "Z")''')
add(f'The true Z coefficient in this additive simulation is 0.4. The sample fit reports {num(reg["Z"],"estimate")} with SE {num(reg["Z"],"se")}. Its remaining coefficients and covariance are available through coef(reg_fit) and vcov(reg_fit).')
h('Read the two formulas separately')
table(['Syntax','What it specifies'],[
 ('measurement_models = "eta =~ ..."','First-stage relation between η and its indicators.'),
 ('mod = eta ~ Z + X_1 + X_2','Second-stage regression coefficients to estimate.')
],[235,281])
add('Omit measurement_models for nonparametric bridges. With mod, assignment_prob is not used because the target is a regression projection. Changing mod by itself does not revise the measurement assumptions.')
add('The package\'s regression GMM is an extension to the paper\'s ATE estimator.','small')

page(12,'Step 11: test observable bridge restrictions')
add('An effect estimate, a measurement model, and the observed bridge moments answer different questions. The package provides a separate specification test for a prespecified finite set of bridge equations.')
code('''check <- nsi_spec_test(
  outcomes = c("Y1", "Y2", "Y3"),
  treatment = "Z", data = dat,
  bridge_basis = list(type = "poly", degree = 1L),
  instrument_basis = list(type = "poly", degree = 1L)
)
summary(check)
check$joint
check$by_bridge''')
box('Executed example result',
 f'Joint J statistic = {num(spec,"statistic")}; degrees of freedom = {int(float(spec["df"]))}; p-value = {num(spec,"p_value")}.')
add('The tested moments are not rejected at the 5% level in this dataset. A small p-value would indicate poor compatibility with at least one tested restriction, the selected function span, or the test conditions. A large p-value does not establish that the latent measurement assumptions or completeness hold.')
h('How this differs from summary(fit)')
table(['Output','Question'],[
 ('summary(fit) p-value','Is the estimated treatment effect zero under the inference conditions?'),
 ('nsi_spec_test() p-value','Can the prespecified bridge family satisfy the observed moments?')
],[214,302])
add('The joint and per-bridge specification p-values are unadjusted. For confirmatory use, specify measurement types, instrument sets, bridge bases, and instrument bases before examining results. The test reports not_testable when its moments do not support a chi-square comparison.')
add('nsi_spec_test() is a package extension. It tests a finite set of observable moments and does not validate every part of the paper\'s measurement model.','small')

page(13,'A categorical example from the paper')
add('The paper also studies five-category measurements. In its Section 7.1 simulation, the benchmark takes values 0, 0.25, 0.5, 0.75 and 1, while the auxiliary items take values 0 through 4. A bridge is a mapping from each auxiliary category to benchmark-scale values.')
table(['Y2 category','0','1','2','3','4'],[
 ('Paper bridge φ2(Y2)','3/70','19/70','35/70','51/70','67/70')
],[119,79,79,79,79,81])
add('For example, category 2 maps to 35/70=0.5. Category 0 maps to 3/70 rather than zero. These bridge values happen to be equally spaced here. Their spacing follows from the simulated measurement distribution, not a general rule for categorical responses.')
sources(('Section 7.1, five-category simulation, printed pp. 22-23',24), ('Supplement D.1, bridge values, PDF p. 58',58))
h('Try the package on that design')
code('''five <- simulate_nsi(800, effect = .06, seed = 42)
fit5 <- estlatent_nsi(
  outcomes = c("Y1", "Y2", "Y3"),
  treatment = "Z", data = five,
  measurement_types = "auto", seed = 2026
)
fit5$settings$measurement_types
summary(fit5)''')
add('Both numeric auxiliaries have five distinct values, so auto chooses categorical bases. The same choice can be supplied as measurement_types = "categorical". The first outcome is used as supplied and does not receive a measurement type.')
h('What auto means here')
add('Auto is a package rule. Factor, text and logical auxiliaries become categorical. A numeric auxiliary becomes categorical when it has at most seven distinct observed values. Other numeric auxiliaries use continuous bases. This rule does not establish a measurement assumption or population identification.')
add('The default without auto is continuous for every auxiliary. Review fit5$settings$measurement_types before interpreting the fit.','small')

page(14,'Adapt the workflow to your study')
table(['Input','When and how to use it'],[
 ('measurement_types','Use explicit categorical or continuous choices, or auto as a starting point. A named vector such as c(Y2="auto",Y3="continuous") overrides selected auxiliaries.'),
 ('instruments','Choose Wj for each auxiliary. Defaults include treatment and the other auxiliaries; conditional bridges also include declared covariates.'),
 ('covariates','Supply pretreatment X when bridge validity and adjustment require it.'),
 ('assignment_prob','ATE calls estimate it by default. Supply the known design probability when available.'),
 ('cluster','Keep independent clusters together in cross-fitting and use cluster-based uncertainty.')
],[148,368])
h('When data use words or factors')
add('For continuous treatment of an auxiliary, numeric values stay numeric and numeric labels keep their values. Logical values score 0/1. Other factors score 1, 2, ... in level order, and text scores by sorted label. Inspect fit$settings$measurement_coding. Explicit categorical handling uses category indicators.')
h('When instruments have limited variation')
add('A continuously distributed auxiliary needs suitable identifying variation in Wj. A binary auxiliary can have enough instrument cells, but scientific bridge assumptions and identification still need attention. The package checks available support and matrix rank, which are only observable diagnostics.')
h('When observations are clustered')
add('Use cluster = "cluster_id" when independent clusters contain several observations. The package keeps clusters together in built-in folds and bases inference on cluster sums. Reliable cluster inference requires sufficiently many independent clusters.')
add('SEM requires continuous numeric indicators and one latent factor. With covariate-dependent calibration or categorical auxiliaries, use nonparametric bridges.','small')
sources(('Section 6.5, covariate adjustment, printed p. 22',23), ('Supplement C.4-C.5, calibration and estimated assignment, SI printed pp. 21-24',55))

page(15,'Where each idea appears in the paper')
add('Use these references to move between the tutorial and the formal arguments. Printed page numbers refer to the manuscript and supplementary appendix. PDF links on the theory pages open the corresponding source pages.')
table(['Question','Paper location'],[
 ('What is the latent effect?','Section 2, printed p. 5'),
 ('What does measurement invariance require?','Section 2, Assumption 1 and Eq. (1), printed pp. 4-5'),
 ('Why does Y1 set the scale?','Section 4.1, Assumption 2, printed p. 11'),
 ('What is a bridge?','Section 4.1, Eq. (3), printed p. 12'),
 ('When can a bridge exist?','Section 5.1, printed pp. 13-14'),
 ('How do observed moments identify it?','Section 5.2, Proposition 3, and Section 6.1, printed pp. 14-15'),
 ('Why does the benchmark difference target τ?','Section 6.1, Eq. (5), printed p. 15'),
 ('How does NSI use additional indicators?','Theorem 1 and Corollary 3, printed pp. 18-19; Eq. (19), p. 20'),
 ('Where do cross-fitting and SEs enter?','Section 6.4, Eqs. (23)-(26), printed pp. 20-21'),
 ('What are the five-category simulation values?','Section 7.1, printed pp. 22-23; Supplement D.1, SI printed p. 24')
],[260,256])
h('Package additions')
add('LatentOutcomes adds GMM pooling of corrected ATE scores, SEM measurement syntax for GMM, second-stage regression GMM, an observed-moment specification test, and the automatic measurement-type rule. Their exact options are documented in help("estlatent_nsi"), help("estlatent_gmm"), and help("nsi_spec_test").')
h('Continue with the installed examples')
code('''vignette("getting-started", package = "LatentOutcomes")
system.file("examples", "paper-guide.R",
            package = "LatentOutcomes")''')
add(f'This tutorial was built from executed examples in LatentOutcomes {VERSION}. The source package includes the generation script, tests, and simulation reports. See the README for GitHub installation and updates.','small')

doc=SimpleDocTemplate(str(OUT),pagesize=(612,792),rightMargin=48,leftMargin=48,
 topMargin=46,bottomMargin=59,title='LatentOutcomes: from the paper to the R package',
 author='LatentOutcomes documentation',subject='Measurement models, bridges, SEM and NSI/GMM explained with paper references')
doc.build(story,onFirstPage=footer,onLaterPages=footer)
print(OUT)
