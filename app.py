import io, os, re, zipfile, textwrap
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import streamlit as st
import plotly.express as px
from Bio import SeqIO
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, PageBreak, KeepTogether

ROOT = Path(__file__).parent
DATA = ROOT / 'data' / 'seed_accessions.csv'
LOGO = ROOT / 'assets' / 'genovex_logo.png'
RED = '#ed1c2e'

MARKERS = {
    'mtrA': {'pattern': r'\bmtrA\b|\bmtrD\b', 'weight': 3, 'group': 'Outer-membrane conduit'},
    'mtrB': {'pattern': r'\bmtrB\b', 'weight': 3, 'group': 'Outer-membrane conduit'},
    'mtrC': {'pattern': r'\bmtrC\b', 'weight': 3, 'group': 'Outer-membrane conduit'},
    'omcA': {'pattern': r'\bomcA\b', 'weight': 3, 'group': 'Outer-membrane cytochrome'},
    'cymA': {'pattern': r'\bcymA\b', 'weight': 2, 'group': 'Inner-membrane quinol dehydrogenase'},
    'omcZ': {'pattern': r'\bomcZ\b', 'weight': 3, 'group': 'Biofilm-associated cytochrome'},
    'omcS': {'pattern': r'\bomcS\b', 'weight': 3, 'group': 'Multiheme cytochrome'},
    'omcE': {'pattern': r'\bomcE\b', 'weight': 2, 'group': 'Multiheme cytochrome'},
    'pilA': {'pattern': r'\bpilA\b|\be-pili\b|\belectrically conductive pilin\b', 'weight': 2, 'group': 'Conductive appendage'},
    'extABCD': {'pattern': r'\bextA\b|\bextB\b|\bextC\b|\bextD\b', 'weight': 3, 'group': 'Geobacter EET pathway'},
    'Pcc proteins': {'pattern': r'\bporin.?cytochrome\b|\bporin.?multiheme cytochrome\b', 'weight': 3, 'group': 'Porin-cytochrome complex'},
    'MHC / multiheme c-type cytochrome': {'pattern': r'multi.?heme.*c.?type cytochrome|c.?type cytochrome.*multi.?heme|\bMHC\b', 'weight': 2, 'group': 'Multiheme cytochrome'},
    'cytochrome c maturation': {'pattern': r'cytochrome c maturation|ccm[ABCDEFGH]', 'weight': 1, 'group': 'Cofactor maturation'},
}

st.set_page_config(page_title='GeneVolt™ | GENOVEX BIOTECH', page_icon='🧬', layout='wide')
st.markdown('''<style>
.stApp {background:#07090d;color:#f4f5f7} [data-testid="stSidebar"]{background:#10141b;border-right:1px solid #3b414b}
h1,h2,h3 {color:#fff!important} .gv-kicker{color:#ed1c2e;font-weight:800;letter-spacing:.18em;text-transform:uppercase;font-size:.76rem}
.gv-sub{color:#aeb7c4;font-size:1rem} .gv-card{background:linear-gradient(145deg,#121821,#090c11);border:1px solid #333c49;border-radius:16px;padding:18px 20px}
.gv-red{color:#ed1c2e} div[data-testid="stMetric"]{background:#111720;border:1px solid #333c49;padding:12px;border-radius:12px}
.stButton>button{background:#ed1c2e;color:white;border:0;border-radius:8px;font-weight:700}
.stButton>button:hover{background:#c91626;color:white;border:0}
[data-testid="stDataFrame"]{border:1px solid #303844;border-radius:10px}
</style>''', unsafe_allow_html=True)

@st.cache_data
def load_seeds():
    return pd.read_csv(DATA)


def scan_text(text, source_name):
    found=[]
    for marker, meta in MARKERS.items():
        matches=list(re.finditer(meta['pattern'], text, flags=re.I))
        if matches:
            found.append({'marker':marker,'group':meta['group'],'weight':meta['weight'],'hits':len(matches),'source':source_name})
    return found


def scan_upload(upload):
    name=upload.name
    raw=upload.getvalue()
    ext=Path(name).suffix.lower()
    results=[]
    if ext in ['.gb','.gbk','.gbff','.genbank']:
        try:
            records=list(SeqIO.parse(io.StringIO(raw.decode('utf-8',errors='replace')),'genbank'))
            for rec in records:
                for feat in rec.features:
                    if feat.type in ('CDS','gene','ncRNA','misc_feature'):
                        q=feat.qualifiers
                        txt=' '.join(str(v) for vals in q.values() for v in (vals if isinstance(vals,list) else [vals]))
                        results += scan_text(txt, rec.id)
            return results, len(records), 'GenBank annotated features'
        except Exception as e:
            return [],0,f'Could not parse GenBank: {e}'
    if ext in ['.gff','.gff3','.gtf']:
        txt=raw.decode('utf-8',errors='replace')
        for line in txt.splitlines():
            if line and not line.startswith('#'):
                cols=line.split('\t')
                if len(cols)>=9: results += scan_text(cols[2]+' '+cols[8], cols[0])
        return results, len(set(x['source'] for x in results)), 'GFF/GTF annotation attributes'
    if ext in ['.faa','.fa','.fasta','.fna']:
        txt=raw.decode('utf-8',errors='replace')
        headers='\n'.join(line for line in txt.splitlines() if line.startswith('>'))
        if ext=='.faa' or (headers and any(re.search(r'product=|gene=|hypothetical|cytochrome',h,re.I) for h in headers.splitlines())):
            return scan_text(headers,name), sum(1 for l in txt.splitlines() if l.startswith('>')), 'FASTA headers (annotation text only)'
        return [],sum(1 for l in txt.splitlines() if l.startswith('>')),'Raw nucleotide FASTA: gene prediction/annotation is required before EET marker mining.'
    if ext in ['.csv','.tsv','.txt']:
        return scan_text(raw.decode('utf-8',errors='replace'),name),0,'Annotation text/table keyword screen'
    return [],0,'Unsupported file type'


def score_markers(found):
    if not found: return 0
    # Unique marker names, capped to avoid repeated annotation text inflating the score.
    unique={x['marker']:x for x in found}
    raw=sum(x['weight'] for x in unique.values())
    return round(min(100, raw/22*100),1)


def make_pdf(seed_df, analyses, app_notes):
    buf=io.BytesIO(); doc=SimpleDocTemplate(buf,pagesize=A4,rightMargin=17*mm,leftMargin=17*mm,topMargin=17*mm,bottomMargin=17*mm)
    styles=getSampleStyleSheet(); styles.add(ParagraphStyle(name='GVTitle',parent=styles['Title'],textColor=colors.HexColor('#ed1c2e'),fontSize=23,leading=27,alignment=TA_CENTER,spaceAfter=5))
    styles.add(ParagraphStyle(name='GVH',parent=styles['Heading2'],textColor=colors.HexColor('#b51225'),spaceBefore=12,spaceAfter=6))
    styles.add(ParagraphStyle(name='GVSmall',parent=styles['BodyText'],fontSize=8,leading=11))
    story=[Paragraph('GENOVEX BIOTECH',styles['GVH']),Paragraph('GeneVolt™ — EET Genome Mining & Strain Prioritisation',styles['GVTitle']),Paragraph('Scientific analysis report',styles['Heading2']),Paragraph(f'Generated: {datetime.now(timezone.utc).strftime("%d %B %Y, %H:%M UTC")}',styles['GVSmall']),Spacer(1,8)]
    story += [Paragraph('1. Executive summary',styles['GVH']),Paragraph(f'The supplied seed accession file contains <b>{len(seed_df)}</b> genome accession records. This report summarises seed-list curation and any annotation files analysed in this session. The marker screen is a transparent heuristic evidence scan, not a trained or independently validated machine-learning model.',styles['BodyText'])]
    story += [Paragraph('2. Seed accession cohort',styles['GVH'])]
    data=[['Organism as supplied','Assembly accession','Evidence / curation note']]
    for _,r in seed_df.iterrows(): data.append([str(r['organism_as_published']),str(r['genbank_assembly_accession']),str(r['curation_note'])[:180]])
    t=Table(data,colWidths=[47*mm,35*mm,95*mm],repeatRows=1)
    t.setStyle(TableStyle([('BACKGROUND',(0,0),(-1,0),colors.HexColor('#202833')),('TEXTCOLOR',(0,0),(-1,0),colors.white),('FONTNAME',(0,0),(-1,0),'Helvetica-Bold'),('FONTSIZE',(0,0),(-1,-1),7),('LEADING',(0,0),(-1,-1),9),('GRID',(0,0),(-1,-1),.35,colors.HexColor('#b7bec8')),('VALIGN',(0,0),(-1,-1),'TOP'),('ROWBACKGROUNDS',(0,1),(-1,-1),[colors.white,colors.HexColor('#f1f3f5')]),('LEFTPADDING',(0,0),(-1,-1),4),('RIGHTPADDING',(0,0),(-1,-1),4)]))
    story.append(t)
    story += [Paragraph('3. Annotation screening results',styles['GVH'])]
    if analyses:
        for a in analyses:
            story.append(Paragraph(f"<b>{a['file']}</b> — {a['method']}; records/sequences observed: {a['records']}; heuristic marker score: {a['score']}/100",styles['BodyText']))
            if a['markers']:
                story.append(Paragraph('Detected marker terms: '+', '.join(f"{m['marker']} ({m['hits']} text hit(s))" for m in a['markers']),styles['GVSmall']))
            else: story.append(Paragraph('No supported EET marker terms detected in the supplied annotation text.',styles['GVSmall']))
    else: story.append(Paragraph('No genome/metagenome annotation files were analysed in this session. Accession identifiers alone do not provide gene-level evidence.',styles['BodyText']))
    story += [Paragraph('4. Interpretation and limitations',styles['GVH']),Paragraph('The score is a screening index based on presence of named marker terms and manually assigned weights. It is not a probability, phenotype measurement, expression estimate, or trained machine-learning prediction. Marker presence must be verified against sequence context, protein domains, orthology, completeness, contamination, and taxonomic assignment. Similar gene names may occur in non-EET contexts. Absence from an annotation file is not evidence of biological absence.',styles['BodyText']),Paragraph('The seed table itself cautions that genus-level association does not establish strain-specific electrode activity; archaeal comparison genomes should be interpreted separately; and iron respiration is not equivalent to demonstrated electrode EET.',styles['BodyText']),Paragraph('5. Recommended validation workflow',styles['GVH']),Paragraph('Retrieve the exact assembly version; inspect annotated CDS/protein sequences; run profile-HMM or orthology searches for curated EET families; assess gene neighbourhoods and multiheme cytochrome domain architecture; check assembly quality and metagenome bin completeness/contamination; then validate shortlisted strains in controlled electrochemical assays (e.g., cyclic voltammetry, chronoamperometry, polarization and power-density measurements) alongside desalination and wastewater-treatment performance.',styles['BodyText']),Paragraph('6. Session notes',styles['GVH']),Paragraph(app_notes,styles['GVSmall']),Spacer(1,10),Paragraph('GENOVEX BIOTECH | Science • Innovation • Better Tomorrows',styles['GVSmall'])]
    doc.build(story); return buf.getvalue()

# Brand header
c1,c2=st.columns([1,4])
with c1:
    if LOGO.exists(): st.image(str(LOGO),use_container_width=True)
with c2:
    st.markdown('<div class="gv-kicker">GENOVEX BIOTECH · SCIENCE · INNOVATION · BETTER TOMORROWS</div>',unsafe_allow_html=True)
    st.title('GeneVolt™')
    st.markdown('<div class="gv-sub">Microbial genome intelligence for extracellular electron transfer and bioelectrochemical applications.</div>',unsafe_allow_html=True)
st.divider()

seeds=load_seeds()
with st.sidebar:
    st.markdown('## <span style="color:#ed1c2e">GeneVolt™</span>',unsafe_allow_html=True)
    page=st.radio('Workspace',['Overview','Seed accession library','Genome mining','Strain prioritisation','Scientific report'])
    st.caption('Prototype v1.0 · GENOVEX BIOTECH')

if 'analyses' not in st.session_state: st.session_state.analyses=[]
if page=='Overview':
    st.markdown('### EET discovery workspace')
    a,b,c=st.columns(3)
    a.metric('Seed accessions',len(seeds)); b.metric('EET marker families',len(MARKERS)); c.metric('Analysed files',len(st.session_state.analyses))
    st.markdown('<div class="gv-card"><div class="gv-kicker">Platform workflow</div><h3>From genome evidence to experimental shortlist</h3><p>Load genome or metagenome annotations, screen for curated EET-associated marker terms, compare evidence profiles and export a traceable scientific report.</p></div>',unsafe_allow_html=True)
    st.warning('Scientific status: GeneVolt v1.0 is a research prototype. Its current marker scoring is an interpretable heuristic, not a trained ML model. Do not treat ranks as experimentally validated strain performance.')
    st.markdown('**Supported inputs**')
    st.write('Annotated GenBank (.gb/.gbk/.gbff), GFF/GTF (.gff/.gff3/.gtf), annotated protein FASTA headers (.faa/.fa/.fasta), and annotation tables/text (.csv/.tsv/.txt). Raw nucleotide FASTA requires upstream gene calling and annotation.')
elif page=='Seed accession library':
    st.markdown('### Seed accession library')
    st.write('The table below is loaded directly from the supplied `literature_seed_accessions_10 (1).csv`. The accession version is retained exactly as supplied.')
    st.dataframe(seeds,use_container_width=True,hide_index=True)
    st.download_button('Download seed accession CSV',seeds.to_csv(index=False).encode(),file_name='genevolt_seed_accessions.csv',mime='text/csv')
    st.info('Curation flags in the source file are preserved. The listing is not proof of EET phenotype or strain-level electrode performance.')
elif page=='Genome mining':
    st.markdown('### Genome & metagenome annotation mining')
    st.write('Upload annotated genome files or metagenome bin annotations. Each file is screened for EET-associated gene/protein terms.')
    uploads=st.file_uploader('Upload one or more annotation files',type=['gb','gbk','gbff','genbank','gff','gff3','gtf','faa','fa','fasta','fna','csv','tsv','txt'],accept_multiple_files=True)
    if st.button('Run EET marker screen',disabled=not uploads):
        new=[]
        for u in uploads:
            markers,records,method=scan_upload(u)
            new.append({'file':u.name,'markers':markers,'records':records,'method':method,'score':score_markers(markers)})
        st.session_state.analyses=new
        st.success(f'Completed screening of {len(new)} file(s).')
    if st.session_state.analyses:
        for a in st.session_state.analyses:
            with st.expander(f"{a['file']} · heuristic score {a['score']}/100",expanded=True):
                st.caption(f"Method: {a['method']} | Records/sequences: {a['records']}")
                if a['markers']: st.dataframe(pd.DataFrame(a['markers']),use_container_width=True,hide_index=True)
                else: st.info('No EET marker terms detected, or input requires upstream annotation.')
elif page=='Strain prioritisation':
    st.markdown('### Candidate strain prioritisation')
    st.write('Ranks only uploaded annotation files screened in the current session. The index is a transparent marker-presence heuristic.')
    if not st.session_state.analyses: st.info('Run a genome mining screen first.')
    else:
        ranked=sorted(st.session_state.analyses,key=lambda x:x['score'],reverse=True)
        tab=pd.DataFrame([{'Rank':i+1,'Genome / bin file':x['file'],'Marker score (0–100)':x['score'],'Distinct markers':len(set(m['marker'] for m in x['markers'])),'Evidence terms':', '.join(sorted(set(m['marker'] for m in x['markers']))) or 'None detected'} for i,x in enumerate(ranked)])
        st.dataframe(tab,use_container_width=True,hide_index=True)
        fig=px.bar(tab,x='Genome / bin file',y='Marker score (0–100)',color='Marker score (0–100)',range_y=[0,100],title='Heuristic EET marker evidence index')
        fig.update_layout(paper_bgcolor='#07090d',plot_bgcolor='#07090d',font_color='white')
        st.plotly_chart(fig,use_container_width=True)
        st.caption('A higher score means more weighted marker terms were found in the supplied annotation text. It does not predict current density, power density, desalination rate or treatment efficiency.')
else:
    st.markdown('### Generate scientific report')
    st.write('Create a PDF report containing the supplied seed accession cohort, session screening outputs, interpretation caveats and recommended validation workflow.')
    st.metric('Seed accessions included',len(seeds)); st.metric('Files screened this session',len(st.session_state.analyses))
    notes=st.text_area('Optional project notes for the report',placeholder='Study name, sample IDs, sequencing platform, annotation pipeline/version, metagenome binning method…')
    pdf=make_pdf(seeds,st.session_state.analyses,notes or 'No additional project notes supplied.')
    st.download_button('Download GeneVolt scientific report (PDF)',pdf,file_name='GeneVolt_scientific_report.pdf',mime='application/pdf',type='primary')
    st.download_button('Download session analysis (JSON)',pd.Series(st.session_state.analyses).to_json(orient='values',force_ascii=False).encode(),file_name='genevolt_session_results.json',mime='application/json')

st.divider()
st.caption('© GENOVEX BIOTECH · GeneVolt™ · Research-use prototype. Predictions require independent sequence and experimental validation.')
