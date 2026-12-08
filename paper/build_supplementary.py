import docx, copy, json, re
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
CM=json.load(open('/home/claude/rafiq/paper/comparison_all.json'))
d=docx.Document('Supp_in.docx'); P=list(d.paragraphs); body=d.element.body
def settext(p,text):
    runs=p._p.findall(qn('w:r'))
    for r in runs[1:]: p._p.remove(r)
    for pe in p._p.findall(qn('w:proofErr')): p._p.remove(pe)
    r=runs[0]
    for t in r.findall(qn('w:t')): r.remove(t)
    t=OxmlElement('w:t'); t.text=text; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve'); r.append(t)
def caption(p,lead,rest):
    """caption paragraphs: first run bold lead, then normal run"""
    runs=p._p.findall(qn('w:r'))
    base=runs[-1]
    for r in runs: p._p.remove(r)
    for pe in p._p.findall(qn('w:proofErr')): p._p.remove(pe)
    for txt,b in ((lead,True),(rest,False)):
        r=copy.deepcopy(base); rp=r.find(qn('w:rPr'))
        if rp is None: rp=OxmlElement('w:rPr'); r.insert(0,rp)
        for tag in ('w:b','w:bCs'):
            for e in rp.findall(qn(tag)): rp.remove(e)
        if b: rp.insert(0,OxmlElement('w:b'))
        for t in r.findall(qn('w:t')): r.remove(t)
        t=OxmlElement('w:t'); t.text=txt; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve'); r.append(t); p._p.append(r)
def set_cell(tc,text):
    p=tc.find(qn('w:p')); rp=None
    for r in p.findall(qn('w:r')):
        rp=r.find(qn('w:rPr'))
        if rp is not None: break
    for ch in list(p):
        if ch.tag!=qn('w:pPr'): p.remove(ch)
    r=OxmlElement('w:r')
    if rp is not None: r.append(copy.deepcopy(rp))
    t=OxmlElement('w:t'); t.text=text; t.set('{http://www.w3.org/XML/1998/namespace}space','preserve'); r.append(t); p.append(r)
def make_table(tmpl,header,rows,widths):
    tbl=copy.deepcopy(tmpl)
    trs=tbl.findall(qn('w:tr')); h,dr=trs[0],trs[1]
    for tr in trs[1:]: tbl.remove(tr)
    grid=tbl.find(qn('w:tblGrid'))
    if grid is not None:
        for g in list(grid): grid.remove(g)
        for w in widths:
            g=OxmlElement('w:gridCol'); g.set(qn('w:w'),str(w)); grid.append(g)
    def fit(tr,vals):
        tcs=tr.findall(qn('w:tc'))
        while len(tcs)<len(vals):
            n=copy.deepcopy(tcs[-1]); tcs[-1].addnext(n); tcs=tr.findall(qn('w:tc'))
        while len(tcs)>len(vals): tr.remove(tcs[-1]); tcs=tr.findall(qn('w:tc'))
        for tc,v,w in zip(tcs,vals,widths):
            set_cell(tc,v); tw=tc.find(qn('w:tcPr')).find(qn('w:tcW')); tw.set(qn('w:w'),str(w)); tw.set(qn('w:type'),'dxa')
    fit(h,header)
    for vals in rows:
        tr=copy.deepcopy(dr); tbl.append(tr); fit(tr,vals)
    return tbl
def mn(x): return ("%.1f"%x).replace("-","−")
def pm(x): return ("−" if x<0 else "+")+"%.1f"%abs(x)
def g(x): return ("%.2g"%x).replace("e-0","e-").replace("e+0","e+")

# title
settext(P[1],"AzDebye: an interactive Debye-Callaway program for fitting lattice thermal conductivity")
# S1 provenance row
t0=d.tables[0]._tbl; rows=t0.findall(qn('w:tr'))
nr=copy.deepcopy(rows[3]); rows[3].addnext(nr)
for tc,v in zip(nr.findall(qn('w:tc')),["Clathrates_Avila2006_digitized_Fig3.xlsx","4 series (n- and p-type Ba8Ga16Ge30 and Ba8Ga16Sn30), 0.6-100 K","Avila et al., Phys. Rev. B 74, 125109 (2006), Fig. 3; arXiv:cond-mat/0606539","Marker coordinates read from the vector graphics with PyMuPDF and the axis calibration (paper/extract_avila_fig3.py); no pixel error, but a plot reading, not the authors' table; cite Ref. 68 when reused"]): set_cell(tc,v)
# S6: caption + table
caption(P[15],"Supplementary Table S6 | ","Nine-mechanism set against the added mechanisms in the eleven real datasets (script paper/comparison_all.py). AICc = n ln(RSS/n) + 2k + 2k(k + 1)/(n − k − 1) on relative residuals; k is the number of free parameters. The numbers of Table 6 of the main paper follow from these values. RES frequency: free for SnSe and Bi2Te2.7Se0.3, fixed at kBΘE/h for the clathrates. SF and RES were not fitted to the five-point Ag2Se data.")
LAB={"Ag2Se sample 1":"Ag2Se, sample 1","Ag2Se sample 2":"Ag2Se, sample 2","Ag2Se sample 3":"Ag2Se, sample 3","Ag2Se sample 4":"Ag2Se, sample 4","Ag2Se sample 5":"Ag2Se, sample 5"}
rows6=[]
for R in CM:
    a=R['added']; n=R['nine']
    rows6.append([LAB.get(R['name'],R['name']),str(R['n']),str(n['k']),mn(n['aicc'])]+[(mn(a[m]['aicc'])+" ("+str(a[m]['k'])+")") if m in a else "not fitted" for m in ("FP","SF","RES")])
tmpl=d.tables[3]._tbl
T6=make_table(tmpl,["Dataset","Points","k (nine)","AICc, nine-mechanism set","AICc, + FP (k)","AICc, + SF (k)","AICc, + RES (k)"],rows6,[2000,800,900,1500,1400,1400,1400])
P[15]._p.addnext(T6)
# S7: clathrate parameters
p7=copy.deepcopy(P[15]._p); T6.addnext(p7); P7=docx.text.paragraph.Paragraph(p7,P[15]._parent)
caption(P7,"Supplementary Table S7 | ","Clathrate fits (script paper/comparison_all.py; 30 points from 0.6 to 100 K, 4 to 100 K for Ba8Ga16Sn30). Structure: 54 atoms in the cell, V = 1252.7 Å3 and vs = 2898 m s⁻¹ for Ba8Ga16Ge30 (cell assumed), V = 1555.2 Å3 and vs = 2250 m s⁻¹ for Ba8Ga16Sn30 (Tables II and V of Ref. 68). Um in s K⁻¹, L in µm, B4 in s K⁻², and CR is the resonance amplitude of the code. The ν0 of RES is the Einstein temperature of the same crystal (87 or 49 K for Ba8Ga16Ge30, 50 K for Ba8Ga16Sn30); the better one is shown. A strength at the lower bound of its search range means the mechanism is not needed.")
rows7=[]
for R in CM[7:]:
    for lab,key in (("nine",None),("+ FP","FP"),("+ SF","SF"),("+ RES","RES")):
        if key is None:
            pp=R['nine']['params']; r2=R['nine']['r2']; rm=R['nine']['rmse_rel']; da="-"; extra="-"
        else:
            a=R['added'][key]; pp=a['params']; r2=a['r2']; rm=a['rmse_rel']; da=pm(a['daicc'])
            extra={"FP":"B4 = "+g(pp.get('B4',0)),"SF":"A_SF = "+g(pp.get('A_SF',0)),"RES":"CR = "+g(pp.get('CR',0))+", ν0 = %.2f THz"%pp.get('nu0_THz',0)}[key]
        rows7.append([R['name'] if key is None else "",lab,g(pp['Um']),g(pp['Gamma']),"%.1f"%pp['L_um'],extra,"%.3f"%r2,"%.1f"%(rm if rm>1 else rm*100) if False else "%.1f"%rm,da])
T7=make_table(tmpl,["Sample","Model","Um","Γ","L (µm)","Added strength","R²","Relative RMSE (%)","ΔAICc"],rows7,[1500,750,950,650,700,2000,750,900,850])
p7.addnext(T7)
# Note S3
n3=copy.deepcopy(P[9]._p); T7.addnext(n3); N3=docx.text.paragraph.Paragraph(n3,P[9]._parent)
caption(N3,"Supplementary Note S3 | ","Reading of the clathrate data. The arXiv version of Ref. 68 stores each marker of Fig. 3 as a vector object. The marker centres were converted with the tick positions of the two logarithmic axes (script paper/extract_avila_fig3.py); the four series are told apart by the marker colour. Below about 10 K the measured κL contains the contribution of tunnelling states, which AzDebye does not have, so the fitted shares describe the model and not the crystals. Ref. 68 itself describes the same data with a model of tunnelling, resonant and Rayleigh scattering, and this work does not replace it.")
# remove 'version' wording if any (none found); save
import sys; sys.path.insert(0,"."); import supp_norm; supp_norm.run_all(d); d.save('Supp_out.docx'); print('ok')
