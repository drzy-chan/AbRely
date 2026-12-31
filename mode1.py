"""Local research-only scores for the paired WB study. Does not modify IF-07, rank products, or read images."""
from pathlib import Path
import json, re, math, hashlib, unicodedata

EXPECTED = 'cd7bb2277389faa8f5d4efd3039074c78057ea1e2ebf3bb886b9fb28ba6a448d'
VERSION = 'context-wb-20261227.1'
KEYS = {'sample', 'location', 'log_length', 'log_mass', 'log_tpm', 'rel_tpm'}
REASONS = {
    "DISABLED": "已关闭无图估计",
    "OUTSIDE_PANEL": "这支抗体不在跨样本验证的 42 支内",
    "TARGET_CONFLICT": "靶点与抗体登记不符",
    "WRONG_SPECIES": "仅支持人源样本",
    "UNKNOWN_SAMPLE": "样本名未收录或未填写",
    "NO_SUPPORT": "该组合缺少可核对的背景或有效记录",
    "MANUAL_FEATURES": "手填属性无法与本研究登记的抗体资料核对",
    "UNAVAILABLE": "本机组合验证文件缺失或校验失败"
}
def norm(v):
    return unicodedata.normalize('NFKC',v).strip().upper() if isinstance(v,str) else ''

def load():
    raw = Path(__file__).with_name('mode1_data.json').read_bytes()
    if hashlib.sha256(raw).hexdigest()!=EXPECTED:
        raise ValueError("数据摘要不匹配")
    cfg=json.loads(raw)
    if cfg['version']!=VERSION or len(cfg['products'])!=42:
        raise ValueError("模型版本不匹配")
    return cfg
try:
    CONFIG=load()
except (ValueError,OSError,TypeError,KeyError):
    CONFIG=None
ALIASES={norm(u):b for b,v in (CONFIG or {}).get('products',{}).items() for u in (v['rrid'],b) if u}
SAMPLES={s:s for s in (CONFIG or {}).get('samples',{})}
SAMPLES['U251']='U251MG'

def product_key(ident):
    return ALIASES.get(re.sub(r'^RRID:\s*','',norm(ident)))

def sample_key(sample):
    word=norm(sample)
    if not word or not re.fullmatch('[A-Z0-9 \\-]+',word):return None
    return SAMPLES.get(re.sub(r'[ -]','',word))

def score(fit,x):
    z=fit['coefs'][0][0]
    for entry,val in zip(fit['basis'],fit['coefs'][0][1:]):
        k=entry['key']
        if k not in KEYS:raise ValueError("不支持的特征")
        if 'value'in entry:
            v=float(x[k]==entry['value'])
        else:
            v=min(5.,max(-5.,(x[k]-entry['mean'])/entry['sd']))
        z+=v*val
    if not math.isfinite(z):raise ValueError("模型分值无效")
    return 1./(1.+math.exp(-min(40.,max(-40.,z))))

def features(v,s):
    q=math.log1p(v['tpm'][s])
    return dict(sample=s,log_tpm=q,rel_tpm=q-v['avg_log'],location=v['location'],
                log_length=math.log(v['length']),log_mass=math.log(v['wt']))

def infer(target,product,species,sample,enabled=True,manual=False):
    # Strict allowlist. Unknown products, unknown samples and species never use the neutral intercept.
    base=dict(version=VERSION,release='1.1.1',task='D_record',split='group',primary={d:None for d in ('Y_S','Y_C1','Y_C2','Y_C3','Y_D')},
              mode='paired_study',score=None,status='WITHHELD',model_calls=0)
    def reject(code):return dict(base,code=code,reason=REASONS[code])
    if not enabled:return reject("DISABLED")
    if not CONFIG:return reject("UNAVAILABLE")
    b=product_key(product)
    if not b:return reject("OUTSIDE_PANEL")
    v=CONFIG['products'][b]
    if norm(target)!=v['gene'].upper():return reject("TARGET_CONFLICT")
    if manual:return reject("MANUAL_FEATURES")
    if norm(species)not in ('HUMAN','人','HOMO SAPIENS','人源'):return reject("WRONG_SPECIES")
    s=sample_key(sample)
    if not s:return reject("UNKNOWN_SAMPLE")
    if s not in v['tpm'] or s not in CONFIG['presence'][b]:
        item=reject("NO_SUPPORT")
        why=CONFIG['refusals'].get(b,{}).get(s)
        if why:
            item['evidence']=why
            item['reason']=("表 5 第 %d 行缺少靶点，无法核实该组合"%why['source_line']
                            if why['code']=='missing_target' else "未找到符合纳入条件的记录或配套背景")
        return item
    features_only=features(v,s)
    models=CONFIG['models'][v['fold']]
    values={lab:score(m,features_only) for lab,m in models.items()}
    # The reference result cannot influence the features, fit or score.
    check=CONFIG['checks'][b].get(s)
    return dict(base,product=b,rrid=v['rrid'],gene=v['gene'],sample=s,display=CONFIG['samples'][s],
                fold=v['fold'],train_rows=models['joint']['n'],train_groups=models['joint']['n_groups'],
                model_calls=len(values),scores=values,score=values['joint'],features=features_only,
                reference=check,background=CONFIG['presence'][b][s],
                status="HELD_OUT" if check is not None else "UNOBSERVED",
                purpose="研究表中非零 WB 候选带读数的模型分值",
                ignored=['dilution_factor','images'],estimated_five_dimensions=0)

def compare(payload):
    if not isinstance(payload,dict) or set(payload)!={'target','product','species','samples'}:
        raise ValueError("请仅提供靶点、抗体、物种与待比较样本")
    if any(not isinstance(payload[k],str) or not payload[k].strip() or len(payload[k])>120 for k in ('target','product','species')):
        raise ValueError("靶点、抗体及物种必须明确")
    samples=payload['samples']
    if not isinstance(samples,list) or not 1<=len(samples)<=11 or any(not isinstance(s,str)or not s.strip()or len(s)>80 for s in samples):
        raise ValueError("请选择 1 至 11 个样本")
    if len(set(sample_key(s)or norm(s) for s in samples))!=len(samples):
        raise ValueError("有重复样本")
    res=[infer(payload['target'],payload['product'],payload['species'],s) for s in samples]
    return dict(version=VERSION,results=res,model_calls=sum(t['model_calls']for t in res),image_calls=0,formal_predictions=0)
