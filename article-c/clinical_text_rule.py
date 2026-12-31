"""Outcome-free, time-aware signals, never export free text."""
import re
def timeaudit(text):
 text=text.lower().replace('\r','')
 hpi=re.split(r'(?:history of present illness|history of presenting illness|history of the present illness|\bhpi)\s*:',text,maxsplit=1)
 history=re.split(r'\n\s*(?:past medical history|past surgical history|pmh|social history|family history|physical exam|pertinent results|hospital course|brief hospital course|medications on admission)\s*:',hpi[1])[0] if len(hpi)>1 else ''
 history=history[:6000]
 course=re.split(r'(?:brief\s+)?hospital\s+course\s*:',text,maxsplit=1)
 course=re.split(r'(?:medications on admission|discharge medications|discharge disposition|discharge diagnosis)\s*:',course[1])[0] if len(course)>1 else ''
 pattern=r'\b(?:uti|utis|urinary (?:tract )?infection|urosepsis|pyelo(?:nephritis)?|cystitis|sepsis|septic shock|pneumonia|pna|bacter[ae]+mia|endocarditis)\b'
 def scan(s,pre):
  found=set()
  for sent in re.split(r'[.;!?]|\bbut\b|\bhowever\b',re.sub(r'\s+',' ',s)):
   if re.search(r'(?:prophyl\w*|ppx).{0,45}(?:antibiotic|abx|ancef|cefazolin|vanco)|(?:antibiotic|abx|ancef|cefazolin|vanco).{0,45}(?:prophyl\w*|ppx)',sent):found.add('ppx')
   if re.search(r'asymptomatic bacteriuria|asymptomatic (?:uti|pyuria)',sent):found.add('asym')
   for m6 in re.finditer(pattern,sent):
    found.add('mention')
    l=sent[max(0,m6.start()-90):m6.start()];r=sent[m6.end():m6.end()+48]
    if re.search(r'\b(no|neg\w* for|without|free of|unlikely|ruled out|denies|denied|not|no evidence of|no signs of|never)\b',l) or re.search(r'^\s*(was |is )?(ruled out|unlikely|negative)',r):found.add('negative');continue
    if re.search(r'\b(hx|history|prior|recurrent|previous|past|recent|resolved|h/o)\b',l):found.add('historical');continue
    if re.search(r'\b(possible|presumed|suspected|asymptomatic|concern for|rule out|r/o|risk of|question of|probable|prophylaxis)\b',l):found.add('uncertain');continue
    found.add('signal')
    if re.search(r'uti|urinary|urosepsis|pyelo|cystitis',m6[0]):found.add('urinary')
    if re.search(r'pre[- ]?op|on (?:admission|arrival|presentation)|prior to (?:admission|surgery)|present on admission',l+r):found.add('early')
    if re.search(r'post[- ]?op|\bpod\s*#?\s*\d|after surgery|after the operation|following surgery',l+r):found.add('post')
    if re.search(r'treat\w*|antibiotic|\babx\b|cipro|ceftriaxone',l+r):found.add('treatment')
  return {pre+k:k in found for k in 'ppx asym mention negative historical uncertain signal urinary early post treatment'.split()}|{pre+'available':len(s.strip())>=50}
 return scan(history,'hx_')|scan(course,'hc_')
