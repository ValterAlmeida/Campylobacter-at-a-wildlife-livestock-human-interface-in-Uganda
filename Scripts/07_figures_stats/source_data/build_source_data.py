import pandas as pd, numpy as np, re, os, glob
from scipy.stats import fisher_exact, mannwhitneyu, contingency
from statsmodels.stats.multitest import multipletests
from openpyxl import Workbook
from openpyxl.styles import Font, Alignment
from openpyxl.utils import get_column_letter
M=os.path.expanduser("~/mnt"); CN=f"{M}/Campy_Nat"; log=[]
def note(*a): s=" ".join(str(x) for x in a); log.append(s); print(s)
def base(p): return os.path.basename(str(p).strip()).replace(".fa","")
def gkey(n):
    m=re.match(r"(GC[AF]_\d+\.\d)",n); return m.group(1) if m else n

# ---------- shared tables ----------
ck=pd.read_csv(f"{M}/AMR/01 - Checkm2_quality_report.tsv",sep="\t")
gt=pd.read_csv(f"{M}/AMR/02 - gtdbtk_all_dRep_MAGs_Refs.tsv",sep="\t")
gt["species_full"]=gt.classification.str.extract(r"s__(.*)$")[0].fillna("")
gt["k"]=gt.user_genome.map(gkey)
def short_sp(s):
    s=str(s).replace("Candidatus ","")
    if not s or s=="nan": return "Unclassified at species level"
    s=re.sub(r"^Campylobacter(_[A-Z])?\s+","C. ",s)
    return s
gt["Species"]=gt.species_full.map(short_sp)
gt.loc[gt.Species=="C. ovis","Species"]="C. vicugnae"   # GTDB R-release reclassified ovis -> vicugnae (as in AMR master table)
gtmap=dict(zip(gt.k,gt.Species)); gtfull=dict(zip(gt.k,gt.classification))

mapping=pd.read_csv(f"{M}/R_read_counts/orion_mapping_file.txt",sep="\t"); mapping["Sample"]=mapping.File.str.extract(r"(ug\d+)")[0]
setting=mapping.set_index("Sample").Group.map({"H-clin":"Human-HB","H-nonclin":"Human-CB"})
panels={}   # sheet -> list of (label, df)
def add(sheet,label,df): panels.setdefault(sheet,[]).append((label,df.reset_index(drop=True)))

# ---------- Fig 1 ----------
T122=f"{M}/Campy_Nature Comms/Plots/Campy_2025_ok.treefile"
tips=re.findall(r"[(,]([^(),:]+):",open(T122).read())
g122=pd.read_csv(f"{M}/Campy_Nature Comms/Plots/Campy_2025_ok_gtdbtk.bac120.summary.tsv",sep="\t",encoding="latin-1",dtype=str).dropna(subset=["user_genome"])
g122["fig_label"]=g122["classification"].str.strip()
g122["Species"]=g122["classification.1"].str.extract(r"s__(.*)$")[0].map(short_sp); g122.loc[g122.Species=="C. ovis","Species"]="C. vicugnae"
g122map=dict(zip(g122.user_genome,g122.Species)); g122full=dict(zip(g122.user_genome,g122["classification.1"])); g122lab=dict(zip(g122.user_genome,g122.fig_label)); g122host=dict(zip(g122.user_genome,g122.Host))
meta=pd.read_excel(f"{CN}/metadata.xlsx"); enh=pd.read_csv(f"{CN}/enhanced_campy_metadata.csv")
h2=pd.read_csv(f"{CN}/metadata.csv"); h2["Genome"]=h2["Unnamed: 0"].map(base)
f1=pd.DataFrame({"Genome":tips}).merge(ck[["Name","Completeness","Contamination","Genome_Size","GC_Content"]].rename(columns={"Name":"Genome"}),on="Genome",how="left")
f1["GTDB-Tk species"]=f1.Genome.map(lambda g: g122map.get(g) or gtmap.get(gkey(g)))
f1["GTDB-Tk classification"]=f1.Genome.map(lambda g: g122full.get(g) or gtfull.get(gkey(g)))
hm=h2.set_index("Genome")
f1["Type"]=f1.Genome.map(lambda g: ("MAGs from this study" if hm.Type.get(g)=="MAG" else "Public") if g in hm.index else None)
em=enh.set_index("user_genome"); mm=meta.set_index("user_genome")
def host(g):
    if g in hm.index and isinstance(hm.Host.get(g),str): return hm.Host[g].strip()
    if isinstance(mm.host.get(g),str): return mm.host[g]
    if isinstance(em.isolation_source.get(g),str): return em.isolation_source[g]
    return None
f1["Host"]=f1.Genome.map(lambda g: (g122host.get(g).strip() if isinstance(g122host.get(g),str) and g122host.get(g).strip() else host(g))).fillna("Not determined")
f1.insert(1,"Species label (as in Fig. 1)",f1.Genome.map(g122lab))
f1["Country / location"]=f1.Genome.map(lambda g: hm.Country.get(g) if g in hm.index else (mm.location.get(g) if isinstance(mm.location.get(g),str) else None))
f1.loc[f1.Type.isna(),"Type"]=f1.Genome.map(lambda g: "MAGs from this study" if mm.location.get(g)=="uganda" else "Public")
f1["Genome_Size"]=f1.Genome_Size; f1=f1.rename(columns={"Genome_Size":"Genome size (bp)","GC_Content":"GC content (fraction)","Completeness":"Completeness (%)","Contamination":"Contamination (%)"})
dstat=pd.read_csv(f"{M}/R_DRAM/genome_stats.tsv",sep="\t").set_index("genome")
f1["Host"]=f1.Host.replace({"Missing":"Not determined","Unknown":"Not determined"})
f1["Genome size (Mb, as labelled in Fig. 1)"]=(f1["Genome size (bp)"]/1e6).round(3)
f1["Note"]=""
figsz={"GCF_001190745.1_ASM119074v1_genomic":2.282,"GCF_008245005.1_ASM824500v1_genomic":1.753,"GCF_004803815.1_ASM480381v1_genomic":2.098}
for g,v in figsz.items():
    i=f1.index[f1.Genome==g][0]
    f1.loc[i,"Completeness (%)"]=float(dstat.loc[g,"completeness score"]); f1.loc[i,"Contamination (%)"]=float(dstat.loc[g,"contamination score"])
    f1.loc[i,"Genome size (Mb, as labelled in Fig. 1)"]=v
    f1.loc[i,"Note"]="Completeness and contamination from DRAM genome_stats; genome size taken from the Fig. 1 label; no CheckM2 record (GC content not available)"
def _cb(x): return "50-60%" if x<60 else "60-70%" if x<70 else "70-80%" if x<80 else "80-90%" if x<90 else "90-100%"
def _kb(x): return "0%" if x==0 else "0-1%" if x<1 else "1-2%" if x<2 else "2-3%" if x<3 else "4-5%" if x<5 else "5%"
f1["Completeness bin (colour strip in Fig. 1)"]=f1["Completeness (%)"].map(_cb)
f1["Contamination bin (colour strip in Fig. 1)"]=f1["Contamination (%)"].map(_kb)
_figlab={"18.gh":"Ug_gh_C.sp1","11.gh06":"Ug_gh_C.sp2","bin.156.hh15":"Ug_Hc15_C. sp900539255","160_sub.gw":"Ug_gnh_C.sp3","maxbin.082_sub.hc18":"Ug_Hnc18_C.infans","maxbin.327.ca":"Ug_ca_C.sp017646085","maxbin.030.go30":"Ug_go30_C.vicugnae"}
f1["Species label (as in Fig. 1)"]=f1.apply(lambda r: _figlab.get(r.Genome, r["Species label (as in Fig. 1)"]),axis=1)
note("Fig1 tips",len(f1),"missing checkm2",f1["Completeness (%)"].isna().sum(),"missing GTDB",f1["GTDB-Tk species"].isna().sum(),"host missing",f1.Host.isna().sum(),"type counts",f1.Type.value_counts().to_dict())
add("Fig 1","1 tips",f1)
add("Fig 1","1 tree",pd.DataFrame({"Newick tree (IQ-TREE, Campy_2025_ok.treefile, 122 genomes)":[open(T122).read().strip()]}))

# ---------- Fig 2 (reproduces "ANI Heatmap.R": fastani_results_2.tsv, filtered as in the script) ----------
ani=pd.read_csv(f"{CN}/fastani_results_2.tsv",sep="\t",header=None,names=["q","r","ANI","frag","tot"])
ani["q"]=ani.q.map(lambda p: os.path.basename(str(p).strip())); ani["r"]=ani.r.map(lambda p: os.path.basename(str(p).strip()))
genomes=list(dict.fromkeys(list(ani.q)+list(ani.r))); ix={g:i for i,g in enumerate(genomes)}
A=np.full((len(genomes),len(genomes)),np.nan)
for q,r,v in zip(ani.q,ani.r,ani.ANI): A[ix[q],ix[r]]=v; A[ix[r],ix[q]]=v
np.fill_diagonal(A,100)
h2["Filename"]=h2["Unnamed: 0"].map(lambda p: os.path.basename(str(p).strip()))
mags8=["maxbin.030.go30.fa","maxbin.327.ca.fa","bin.156.hh15.fa","11.gh06.fa","160_sub.gw.fa","maxbin.082_sub.hc18.fa","18.gh.fa","228_sub.gh.fa"]
mf=h2[((h2.Type=="Ref")|h2.Filename.isin(mags8))&(h2.Filename!="GCF_002139055.1_ASM213905v1_genomic.fa")].copy()
mf["Host2"]=mf["Human/NHP"].astype(str).str.strip().replace("nan",np.nan)
mf.loc[mf.Filename=="maxbin.030.go30.fa","Host2"]="Goat"; mf.loc[mf.Filename=="maxbin.327.ca.fa","Host2"]="Cattle"
mf["Host2"]=mf.Host2.fillna("Others")
spmap={"GCF_002139235.1_ASM213923v1_genomic.fa":"C. lanienae","GCF_002139825.2_ASM213982v2_genomic.fa":"C. vicugnae","GCA_017506845.1_ASM1750684v1_genomic.fa":"C. sp017506845","GCF_937896755.1_SRR6425761_bin.145_CONCOCT_v1.1_MAG_genomic.fa":"C. sp017646085","GCA_963591955.1_H07622-L1_cleanbin_000012_GreatApes_genomic.fa":"C. infans","GCF_013416015.1_ASM1341601v1_genomic.fa":"C. infans","maxbin.082_sub.hc18.fa":"C. infans","bin.156.hh15.fa":"C. sp900539255","maxbin.030.go30.fa":"C. vicugnae","maxbin.327.ca.fa":"C. sp017646085","GCF_006864425.1_ASM686442v1_genomic.fa":"C. troglodytis"}
mf["Species"]=mf.Filename.map(spmap).fillna("Other Campylobacter")
mf["Genome source"]=mf.Type.map({"MAG":"MAGs from this study","Ref":"Publicly available"})
keep=[g for g in genomes if g in set(mf.Filename)]
mat=pd.DataFrame(A,index=genomes,columns=genomes).loc[keep,keep]
mfm=mf.set_index("Filename").loc[keep]
note("Fig2 heatmap genomes",len(keep),"| MAGs from this study present",int((mfm["Genome source"]=="MAGs from this study").sum()),"of 8 | missing MAGs:",[m for m in mags8 if m not in keep],"| species:",mfm.Species.value_counts().to_dict(),"| host:",mfm.Host2.value_counts().to_dict())
note("Fig2 ANI cells filled",int(mat.notna().sum().sum()),"of",mat.size,"| rows with no off-diagonal ANI:",int((mat.notna().sum(axis=1)<=1).sum()))
ann=pd.DataFrame({"Genome":[k.replace(".fa","") for k in keep],"Genome source":mfm["Genome source"].values,"Host":mfm.Host2.values,"Species":mfm.Species.values})
m2=mat.copy(); m2.columns=[f"ANI vs {c.replace('.fa','')}" for c in m2.columns]; m2=m2.reset_index(drop=True)
add("Fig 2","2",pd.concat([ann,m2],axis=1))

# ---------- Fig 3 / Supp Fig 2 / Table 1 (Kraken2/Bracken) ----------
liv=pd.read_excel(f"{CN}/Orion_campy_livestock_kraken2.xlsx").set_index("name"); liv.columns=[c.split("_")[0] for c in liv.columns]
liv_host=pd.Series({s:("Cattle" if int(s[2:])<=484 else "Goat") for s in liv.columns})
four=["Campylobacter devanensis","Campylobacter lanienae","Campylobacter porcelli","Campylobacter vicugnae"]
pct=liv.loc[four].T*100; pct.index.name="Sample"
p3=pct.copy(); tot=p3.sum(axis=1); keep=tot>0
prop=p3[keep].div(tot[keep],axis=0)
f3a=prop.reset_index(); f3a.insert(1,"Host",liv_host[f3a.Sample].values); f3a.columns=["Sample","Host"]+[f"Proportion of the four species: {c.replace('Campylobacter ','C. ')}" for c in four]
note("Fig3a samples with >=1 of the four species: cattle",(f3a.Host=="Cattle").sum(),"goat",(f3a.Host=="Goat").sum())
add("Fig 3","3a",f3a)
f3b=pct.reset_index(); f3b.insert(1,"Host",liv_host[f3b.Sample].values); f3b.columns=["Sample","Host"]+[f"Relative abundance (%): {c.replace('Campylobacter ','C. ')}" for c in four]
add("Fig 3","3b",f3b)
st=pd.read_csv(f"{CN}/campylobacter_species_stats.csv")
add("Fig 3","3b tests",st.rename(columns={"name":"Species","wilcox_p_raw":"Wilcoxon p (cattle vs goat)","fisher_p_raw":"Fisher p (prevalence)","median_cattle":"Median % cattle","median_goat":"Median % goat","prev_cattle":"Prevalence % cattle","prev_goat":"Prevalence % goat"})[["Species","Wilcoxon p (cattle vs goat)","Fisher p (prevalence)","Median % cattle","Median % goat","Prevalence % cattle","Prevalence % goat"]])
# check stats reproduce
for sp in four:
    v=liv.loc[sp]*100; a=v[liv_host=="Cattle"]; b=v[liv_host=="Goat"]
    p=mannwhitneyu(a,b,alternative="two-sided",method="asymptotic").pvalue
    r=st.set_index("name").loc[sp]; note("check",sp,"wilcox",round(p,4),"vs file",round(r.wilcox_p_raw,4),"| median goat",round(b.median(),3),"vs",r.median_goat)

hum=pd.read_excel(f"{CN}/Orion_campy_humans_kraken2.xlsx").set_index("name"); hum.columns=[c.split("_")[0] for c in hum.columns]
hp=hum.T*100; hp.index.name="Sample"; hp["Setting"]=setting.reindex(hp.index).values
s2a=hp[["Setting","Campylobacter coli","Candidatus Campylobacter infans","Campylobacter jejuni"]].reset_index()
s2a.columns=["Sample","Setting","Relative abundance (%): C. coli","Relative abundance (%): C. infans","Relative abundance (%): C. jejuni"]
s2a_f=s2a.copy()
for c in list(s2a.columns[2:]): s2a[c.replace("(%)","(fraction, as plotted)")]=s2a[c]/100
note("S2a humans",len(s2a),s2a.Setting.value_counts().to_dict(),"means %:",s2a.iloc[:,2:].mean().round(4).to_dict())
_diar={"ug347":"Severe diarrhoea","ug353":"Diarrhoea","ug358":"Diarrhoea","ug376":"Diarrhoea","ug393":"Diarrhoea","ug394":"Diarrhoea","ug398":"Diarrhoea"}
s2a["Diarrhoea (community-based; red points in Supp Fig 2a)"]=s2a.Sample.map(_diar).fillna("Not reported")
add("Supp Fig 2","S2a",s2a)
ag=pd.read_excel(f"{CN}/agrf_all_hosts.xlsx").set_index("name")
pool=pd.read_csv(f"{M}/R_coverage/mapping_file.txt",sep="\t").set_index("File")
gname={"G-nonhab":"Gorilla-NH","G-hab":"Gorilla-H","H-clin":"Human-HB","H-nonclin":"Human-CB","Cattle":"Cattle","Goat":"Goats"}
spb=["Candidatus Campylobacter infans","Campylobacter vicugnae","Campylobacter jejuni","Campylobacter devanensis"]
pb=(ag.loc[spb].T*100); pb.index.name="Pool"; pb.insert(0,"Host group",pool.Group.map(gname).reindex(pb.index).values)
pb.columns=["Pool" if c=="Pool" else c for c in pb.columns]
pbm=pb.reset_index(); pbm.columns=["Pool","Host group"]+[f"Relative abundance (%): {c.replace('Candidatus ','').replace('Campylobacter ','C. ')}" for c in spb]
note("S2b pooled means by group (%)"); note(pbm.groupby("Host group").mean(numeric_only=True).round(3).to_string())
add("Supp Fig 2","S2b pools",pbm)
gm=pbm.groupby("Host group",sort=False).mean(numeric_only=True).reset_index(); gm.columns=["Host group"]+[c.replace("Relative abundance (%)","Mean relative abundance (%)") for c in gm.columns[1:]]
add("Supp Fig 2","S2b means",gm)

# Table 1
rows=[]; ps=[]
sp3={"C. coli":"Campylobacter coli","C. jejuni":"Campylobacter jejuni","C. infans":"Candidatus Campylobacter infans"}
t1s=hp[["Setting"]].copy()
for k,c in sp3.items():
    pos=hp[c]>0; t1s[f"{k} abundance (%)"]=hp[c]; t1s[f"{k} positive"]=np.where(pos,"Yes","No")
    a=pos[hp.Setting=="Human-HB"]; b=pos[hp.Setting=="Human-CB"]
    tab=np.array([[a.sum(),len(a)-a.sum()],[b.sum(),len(b)-b.sum()]])
    p=fisher_exact(tab)[1]; orr=contingency.odds_ratio(tab,kind="conditional"); ci=orr.confidence_interval(0.95)
    rows.append([k,int(a.sum()),len(a),a.mean()*100,int(b.sum()),len(b),b.mean()*100,p,orr.statistic,ci.low,ci.high])
t1=pd.DataFrame(rows,columns=["Species","Healthcare-based positive","Healthcare-based n","Healthcare-based prevalence (%)","Community-based positive","Community-based n","Community-based prevalence (%)","Fisher exact p (two-sided)","Odds ratio (conditional MLE)","OR 95% CI low","OR 95% CI high"])
note("Table1:\n"+t1.round(3).to_string())
t1s=t1s.reset_index(); add("Supp Table 1","ST1 summary",t1); add("Supp Table 1","ST1 samples",t1s)

# ---------- Fig 4 ----------
ab=pd.read_csv(f"{M}/R_read_counts/SourceData_fig4ab_normalised_abundance.csv")
diar={"ug347":"Severe diarrhoea","ug353":"Diarrhoea","ug358":"Diarrhoea","ug376":"Diarrhoea","ug393":"Diarrhoea","ug394":"Diarrhoea","ug398":"Diarrhoea"}
ab["Diarrhoea (community-based)"]=ab.Sample.map(diar).fillna("Not reported")
def ab_panel(df,sp,tag):
    d=df[["Sample","Group_label",f"mapped_reads_{tag}","library_size",f"Normalized_Abundance_{tag}",f"Log10_norm_abundance_plus1_{tag}","Diarrhoea (community-based)"]].copy()
    d.columns=["Sample","Setting","Mapped reads","Library size (host-filtered reads)","Normalised abundance (reads x 1e9 / (library size x genome length))","Log10(normalised abundance + 1)","Diarrhoea (community-based)"]
    return d
add("Fig 4","4a (C. infans)",ab_panel(ab,"infans","infans")); add("Fig 4","4b (C. sp900539255)",ab_panel(ab,"sp900","sp900"))
ag_=pd.read_csv(f"{CN}/Infans_age.csv"); ag_.columns=["Sample","Age (years)","C. infans relative abundance (fraction of classified reads)"]
ab_=ag_.iloc[:,2]; ag_["C. infans detected (abundance > 0)"]=np.where(ab_>0,1,0)
ag_["C. infans relative abundance (%)"]=ab_*100
pos=ag_[ab_>0].copy(); y=np.log(pos.iloc[:,2]); X=np.c_[np.ones(len(pos)),pos["Age (years)"]]
beta=np.linalg.lstsq(X,y,rcond=None)[0]; res=y-X@beta; H=X@np.linalg.inv(X.T@X)@X.T; h=np.diag(H); p=2; s2=(res**2).sum()/(len(y)-p)
cook=res**2/(p*s2)*h/(1-h)**2; pos["Cook's distance"]=cook.values if hasattr(cook,"values") else cook
pos["Outlier (Cook's D > 4/n)"]=np.where(pos["Cook's distance"]>4/len(pos),"Yes","No")
note("Age file rows",len(ag_),"positives",len(pos),"outliers",(pos["Outlier (Cook's D > 4/n)"]=="Yes").sum(),"| max abundance",ab_.max())
add("Fig 4","4c",ag_[["Sample","Age (years)","C. infans detected (abundance > 0)"]])
add("Fig 4","4d",pos[["Sample","Age (years)","C. infans relative abundance (fraction of classified reads)","C. infans relative abundance (%)","Cook's distance","Outlier (Cook's D > 4/n)"]])

# ---------- Supp Fig 1 ----------
b1=pd.read_csv(f"{M}/R_coverage/bin_coverage_taxonomy.tsv",sep="\t"); b1["GTDB-Tk species"]=b1.bin_id.map(lambda g: gtmap.get(gkey(g)))
pools=[c for c in b1.columns if c.startswith("UG_DNA")]
z=np.log10(b1[pools]+1); z=z.sub(z.mean(axis=1),axis=0).div(z.std(axis=1,ddof=1),axis=0)
lab=dict(re.findall(r'"([^"]+)"\s*=\s*"(Ug_[^"]+)"',"".join(open(f"{M}/R_coverage/Coverage_Campy_sp900_coverage_script.R").readlines()[560:700])))
b1["MAG label in figure"]=b1.bin_id.map(lab); note("S1 labels found",b1["MAG label in figure"].notna().sum(),"of",len(b1))
b1a=b1[["bin_id","MAG label in figure","GTDB-Tk species"]+pools].rename(columns={"bin_id":"MAG"}); b1z=pd.concat([b1[["bin_id"]].rename(columns={"bin_id":"MAG"}),z.round(6)],axis=1)
b1z.columns=["MAG"]+[f"z-score {c}" for c in pools]
add("Supp Fig 1","S1 coverage",b1a); add("Supp Fig 1","S1 z-score",b1z)
add("Supp Fig 1","S1 pools",pd.DataFrame({"Pool":pools,"Host group":[gname[pool.Group[p]] for p in pools]}))

# ---------- Supp Fig 3 ----------
c3=pd.read_csv(f"{M}/Downloads--Campy_mapping/3 - campy_species_read_counts_human_individual.tsv",sep="\t")
c3["Sample"]=c3.Sample.str.replace("_hostFilt","")
c3.columns=["Sample","C. jejuni mapped reads","C. coli mapped reads","C. infans mapped reads","C. sp900539255 mapped reads"]
c3.insert(1,"Setting",setting.reindex(c3.Sample).values)
note("S3 humans",len(c3),"totals",c3.iloc[:,2:].sum().to_dict())
add("Supp Fig 3","S3a-b",c3)
un=pd.read_csv(f"{M}/SourceData_extra/species_unmapped_to_jeju_individual.tsv",sep="\t")
un["src"]=un.Sample.str.extract(r"_(C_infans|C_sp900)$")[0]; un["S"]=un.Sample.str.extract(r"(ug\d+)")[0]
w=un.pivot(index="S",columns="src",values=["C_jejuni_Count","C_coli_Count"])
both=pd.read_csv(f"{M}/R--Campy_mapping/C_jejuni_counts_from_unmap.tsv",sep="\t").set_index("Sample").iloc[:,0]
c3c=pd.DataFrame({"Sample":w.index,"Setting":setting.reindex(w.index).values,
 "C. jejuni reads (unmapped from C. infans)":w[("C_jejuni_Count","C_infans")].values,
 "C. jejuni reads (unmapped from C. sp900539255)":w[("C_jejuni_Count","C_sp900")].values,
 "C. jejuni reads (unmapped from both C. infans and sp900539255)":both.reindex(w.index).values,
 "C. coli reads (unmapped from C. infans)":w[("C_coli_Count","C_infans")].values,
 "C. coli reads (unmapped from C. sp900539255)":w[("C_coli_Count","C_sp900")].values})
tot=[("C. infans",c3.iloc[:,4-1].sum()),("C. sp900539255",c3.iloc[:,5-1].sum()),("C. jejuni",c3.iloc[:,2].sum()),("C. coli",c3.iloc[:,3].sum())]
tot=[("C. infans",c3["C. infans mapped reads"].sum()),("C. sp900539255",c3["C. sp900539255 mapped reads"].sum()),("C. jejuni",c3["C. jejuni mapped reads"].sum()),("C. coli",c3["C. coli mapped reads"].sum())]+[(c.replace(" reads",""),c3c[c].sum()) for c in c3c.columns[2:]]
d3=pd.DataFrame(tot,columns=["Series","Total mapped reads"]); d3["Total mapped reads"]=d3["Total mapped reads"].astype(int)
note("S3c rows",len(c3c),"| S3d totals:",dict(d3.values.tolist()))
add("Supp Fig 3","S3c",c3c); add("Supp Fig 3","S3d",d3)
# ---------- Supp Fig 5, 6 ----------
_cc=pd.read_csv(f"{M}/Data availability/all_samples_competitive_counts.tsv",sep="\t"); _aa=pd.read_csv(f"{M}/Data availability/all_samples_competitive_AS.tsv",sep="\t")
s5=_cc.merge(_aa[["Sample","infans_sp900_meanAS","C_jejuni_meanAS"]],on="Sample",how="left")
s5=pd.DataFrame({"Sample":s5.Sample,
 "Reads assigned to C. infans/sp900539255":s5.infans_sp900_reads,
 "Mean alignment score C. infans/sp900539255":s5.infans_sp900_meanAS,
 "Reads assigned to C. jejuni":s5.C_jejuni_reads,
 "Mean alignment score C. jejuni":s5.C_jejuni_meanAS})
s5["Abundance class"]=np.where(s5["Reads assigned to C. infans/sp900539255"]>=500,"High abundance (>=500 reads)","Low abundance (<500 reads)")
s5["AS difference (MAG minus C. jejuni)"]=s5["Mean alignment score C. infans/sp900539255"]-s5["Mean alignment score C. jejuni"]
s5["Plotted in Supp Fig 5"]=np.where(s5["Mean alignment score C. infans/sp900539255"].notna()&s5["Mean alignment score C. jejuni"].notna(),"Yes","No (no reads assigned to one of the two groups, so no mean alignment score)")
note("S5: samples",len(s5),"plotted",(s5["Plotted in Supp Fig 5"]=="Yes").sum(),"jejuni reads",s5["Reads assigned to C. jejuni"].sum(),"unplotted",s5[s5["Plotted in Supp Fig 5"]!="Yes"][["Sample","Reads assigned to C. infans/sp900539255","Reads assigned to C. jejuni"]].values.tolist())
add("Supp Fig 5","S5",s5)
s6=pd.read_csv(f"{M}/R_read_counts/SourceData_figS6_concatenated_normalised_abundance.csv"); s6["Diarrhoea (community-based)"]=s6.Sample.map(diar).fillna("Not reported")
add("Supp Fig 6","S6a (C. infans, concatenated MAGs)",ab_panel(s6,"infans","infans")); add("Supp Fig 6","S6b (C. sp900539255, concatenated MAGs)",ab_panel(s6,"sp900","sp900"))
# ---------- Supp Fig 8, 9 ----------
K=f"{CN}/Kofam_scan/"
add("Supp Fig 8","S8a",pd.read_csv(K+"Full_Kegg_Module_Comparison_with_Pvalues.csv").rename(columns={"C. infans":"Completeness C. infans","C. sp900":"Completeness C. sp900539255"}))
add("Supp Fig 8","S8b",pd.read_csv(K+"Top17_Sig_Module_Legend_Details.csv").rename(columns={"C. infans":"Average completeness C. infans","C. sp900":"Average completeness C. sp900539255"}))
CZ=f"{M}/R_DRAM/C_infans_vs_C_sp900/Cazy/"
add("Supp Fig 9","S9 heatmap values",pd.read_csv(CZ+"SourceData_figS9_GH_heatmap_log2_values.csv"))
add("Supp Fig 9","S9 raw hits",pd.read_csv(CZ+"SourceData_figS9_GH_raw_hits.csv"))
add("Supp Fig 9","S9 tests",pd.read_csv(CZ+"SourceData_figS9_GH_wilcoxon_FDR.csv"))

# per-genome pathway / polyphenolic presence (metadata_metabolism_2.xlsx) + Fisher exact tests
mm2=pd.read_excel(f"{M}/R_DRAM/C_infans_vs_C_sp900/metadata_metabolism_2.xlsx")
mm2["Species"]=mm2.Taxonomy.str.replace("Campylobacter ","C. ",regex=False)
pcols={"Sulphur metabolism: thiosulphate => sulphite":"Thiosulphate to sulphite (thiosulphate-polysulphide reductase)","Nitrogen metabolism: nitrous oxide => nitrogen":"Nitrous oxide to nitrogen (N2O reduction)","CAZy: Polyphenolics":"Polyphenolic CAZy pathways"}
def pres(c): return mm2[c].map({True:"Present",False:"Absent"})
gen=mm2[["Genome","Species","Type","Host","Completeness"]].rename(columns={"Completeness":"Completeness (%)"})
ft=[]
for c,lab in pcols.items():
    a=mm2[mm2.Species=="C. infans"][c].astype(bool); b=mm2[mm2.Species=="C. sp900539255"][c].astype(bool)
    p=fisher_exact([[a.sum(),(~a).sum()],[b.sum(),(~b).sum()]])[1]
    ft.append({"Pathway":lab,"C. infans, genomes with pathway":int(a.sum()),"C. infans, total genomes":len(a),"C. sp900539255, genomes with pathway":int(b.sum()),"C. sp900539255, total genomes":len(b),"Fisher exact test, two-sided P":p})
ft=pd.DataFrame(ft)
note("pathway Fisher:",ft.values.tolist())
g8=gen.copy()
for c in list(pcols)[:2]: g8[pcols[c]]=pres(c)
g9=gen.copy(); g9[pcols["CAZy: Polyphenolics"]]=pres("CAZy: Polyphenolics")
add("Supp Fig 8","S8 per-genome pathway presence",g8)
add("Supp Fig 8","S8 pathway Fisher tests",ft.iloc[:2])
add("Supp Fig 9","S9 per-genome polyphenolics",g9)
add("Supp Fig 9","S9 polyphenolics Fisher test",ft.iloc[2:])

# ---------- Supp Tables 2, 3 ----------
W=f"{M}/r_figures_ARG_virulence/Campylobacter_supplementary_tables.xlsx"
G=pd.read_excel(W,sheet_name="Genomes")
G["GTDB-Tk species"]=G.Genome.map(lambda g: gtmap.get(gkey(g)))
disc=G[G["GTDB-Tk species"].notna()&(G["GTDB-Tk species"]!=G.Species)]
note("Tables2/3 genomes",len(G),"with GTDB-Tk species",G["GTDB-Tk species"].notna().sum(),"disagree with workbook:",disc[["Genome","Species","GTDB-Tk species"]].values.tolist())
note("still without GTDB-Tk species:",G["GTDB-Tk species"].isna().sum(),G[G["GTDB-Tk species"].isna()]["Species basis"].astype(str).str[:20].value_counts().to_dict())
md=pd.read_excel(f"{M}/R_DRAM/C_infans_vs_C_sp900/Cazy/metadata_metabolism_2.xlsx").set_index("Genome").Taxonomy.map(lambda t: short_sp(str(t).replace("Campylobacter ","Campylobacter ",1)))
G["DRAM-set taxonomy"]=G.Genome.map(md)
d2=G[G["GTDB-Tk species"].isna()&G["DRAM-set taxonomy"].notna()]
note("resolved via metadata_metabolism_2:",len(d2),"agree with workbook:",int((d2["DRAM-set taxonomy"]==d2.Species).sum()),"disagree:",d2[d2["DRAM-set taxonomy"]!=d2.Species][["Genome","Species","DRAM-set taxonomy"]].values.tolist())
G["Species (used)"]=G["GTDB-Tk species"].fillna(G["DRAM-set taxonomy"]).fillna(G.Species)
note("Species basis now: GTDB-Tk",G["GTDB-Tk species"].notna().sum(),"| DRAM set",(G["GTDB-Tk species"].isna()&G["DRAM-set taxonomy"].notna()).sum(),"| workbook only",(G["GTDB-Tk species"].isna()&G["DRAM-set taxonomy"].isna()).sum(),G[G["GTDB-Tk species"].isna()&G["DRAM-set taxonomy"].isna()].Species.value_counts().to_dict())
cols_arg=["Genome","Origin","Species (used)","In Tables S2/S3","blaOXA-471_1","blaOXA-193_1","blaOXA-489_1","tet(W)_5"]
cols_vir=["Genome","Origin","Species (used)","In Tables S2/S3","cheY (VFDB)","fliN (VFDB)","cheA","cheW","fliM","fliG","fliN","Flagellin (flaA/flaB)","motA","Flagellar core (fliM+fliG+flagellin+motA)"]
add("Supp Table 2","ST2 genomes",G[cols_arg].rename(columns={"Species (used)":"Species"}))
add("Supp Table 2","ST2 hits",pd.read_excel(W,sheet_name="ARG_hits"))
add("Supp Table 3","ST3 genomes",G[cols_vir].rename(columns={"Species (used)":"Species"}))
add("Supp Table 3","ST3a VFDB hits",pd.read_excel(W,sheet_name="VFDB_hits"))

# ---------- write ----------
def combine(lst):
    parts=[];names=[];n=max(len(d) for _,d in lst)
    for i,(lab,d) in enumerate(lst):
        d=d.copy(); d.columns=[f"{lab} | {c}" for c in d.columns]; parts.append(d.reindex(range(n)))
        if i<len(lst)-1: parts.append(pd.DataFrame({" "*(i+1):[None]*n}))
    return pd.concat(parts,axis=1)
order=["Fig 1","Fig 2","Fig 3","Fig 4","Supp Fig 1","Supp Fig 2","Supp Fig 3","Supp Fig 5","Supp Fig 6","Supp Fig 8","Supp Fig 9","Supp Table 1","Supp Table 2","Supp Table 3"]
wb=Workbook(); wb.remove(wb.active)
for sh in order:
    df=combine(panels[sh]); ws=wb.create_sheet(sh)
    ws.append([str(c) for c in df.columns])
    for row in df.itertuples(index=False,name=None):
        ws.append([None if (isinstance(v,float) and np.isnan(v)) or v is pd.NA or v is None else (v.item() if hasattr(v,"item") else v) for v in row])
    for c in ws[1]: c.font=Font(bold=True); c.alignment=Alignment(wrap_text=True,vertical="top")
    ws.freeze_panes="A2"
    for i,col in enumerate(df.columns,1):
        w=min(max(len(str(col))*0.55,10),38); ws.column_dimensions[get_column_letter(i)].width=w
        if str(col).strip()=="" : ws.column_dimensions[get_column_letter(i)].width=3
    note("sheet",sh,df.shape)
p=wb.properties; p.creator="Valter Almeida"; p.lastModifiedBy="Valter Almeida"; p.title="Source Data"
p.subject="Source Data for: Genome-resolved metagenomics of Campylobacter at a wildlife-livestock-human interface in Uganda reveals novel species"; p.description=None; p.keywords=None; p.category=None
out=f"{M}/Campy_Nature Comms/Source_Data_output/Source Data.xlsx"; wb.save(out); note("saved",out)
open(os.path.expanduser("~/sd_build/log.txt"),"w").write("\n".join(log))
