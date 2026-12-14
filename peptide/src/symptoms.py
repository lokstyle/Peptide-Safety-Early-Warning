"""Symptom lexicon. Each symptom maps to
  post   : regex patterns for lay wording in posts
  meddra : MedDRA preferred terms used in FAERS
  pubmed : search phrase for PubMed
Lay synonyms were drafted from MedDRA lowest level terms and common forum wording."""
import re

S = {
 "nausea":            (r"nause\w*|queas\w*|felt sick to my stomach|sick to (my|the) stomach|wanted to (throw up|puke)", ["NAUSEA"], "nausea"),
 "vomiting":          (r"vomit\w*|threw up|throwing up|puk(e|ed|ing)", ["VOMITING"], "vomiting"),
 "headache":          (r"headache\w*|head ache\w*|migraine\w*|head (is )?pounding", ["HEADACHE", "MIGRAINE"], "headache"),
 "dizziness":         (r"dizz\w*|lightheaded\w*|light headed|vertigo|room spinning", ["DIZZINESS", "VERTIGO"], "dizziness"),
 "fatigue":           (r"fatigue\w*|tired(ness)?|exhaust\w*|letharg\w*|lethargic|no energy|wiped out", ["FATIGUE", "ASTHENIA", "LETHARGY"], "fatigue"),
 "insomnia":          (r"insomnia|can'?t sleep|cannot sleep|couldn'?t sleep|trouble sleeping|sleepless", ["INSOMNIA"], "insomnia"),
 "somnolence":        (r"drows\w*|somnolen\w*|sleepy|groggy", ["SOMNOLENCE"], "somnolence"),
 "anxiety":           (r"anxi\w*|panic attack\w*|on edge|jittery|jitters", ["ANXIETY", "PANIC ATTACK"], "anxiety"),
 "depression":        (r"depress\w*|low mood|anhedoni\w*", ["DEPRESSION", "DEPRESSED MOOD"], "depression"),
 "brain_fog":         (r"brain fog|foggy|can'?t focus|cognitive (issues|problems)", ["DISTURBANCE IN ATTENTION", "FEELING ABNORMAL"], "cognitive impairment"),
 "flushing":          (r"flush\w*|red face|face (went|turned) red", ["FLUSHING"], "flushing"),
 "hot_flush":         (r"hot flash\w*|hot flush\w*|night sweats?", ["HOT FLUSH", "NIGHT SWEATS"], "hot flashes"),
 "hyperhidrosis":     (r"sweat(ing|y)|hyperhidrosis|drenched", ["HYPERHIDROSIS"], "hyperhidrosis"),
 "tachycardia":       (r"tachycard\w*|racing heart|heart rac\w*|heart rate (went|was) up|high heart rate|heart pounding", ["TACHYCARDIA", "HEART RATE INCREASED"], "tachycardia"),
 "palpitations":      (r"palpitation\w*|heart flutter\w*|skipped beats?|pvcs?", ["PALPITATIONS"], "palpitations"),
 "hypertension":      (r"high blood pressure|blood pressure (went|was|is) up|bp (spike|went up|high)|hypertens\w*", ["HYPERTENSION", "BLOOD PRESSURE INCREASED"], "hypertension"),
 "hypotension":       (r"low blood pressure|hypotens\w*|bp (dropped|tanked|low)|blood pressure dropped", ["HYPOTENSION", "BLOOD PRESSURE DECREASED"], "hypotension"),
 "syncope":           (r"faint\w*|passed out|blacked out|syncope", ["SYNCOPE", "LOSS OF CONSCIOUSNESS"], "syncope"),
 "chest_pain":        (r"chest pain\w*|chest tight\w*|tightness in (my )?chest", ["CHEST PAIN", "CHEST DISCOMFORT"], "chest pain"),
 "dyspnoea":          (r"short(ness)? of breath|hard to breathe|can'?t breathe|breathless\w*|dyspn\w*", ["DYSPNOEA"], "dyspnea"),
 "injection_site":    (r"injection site|welt\w*|red(ness)? (bump|spot|mark)|itchy bump|lump at|post injection pain", ["INJECTION SITE REACTION", "INJECTION SITE PAIN", "INJECTION SITE ERYTHEMA", "INJECTION SITE SWELLING", "INJECTION SITE PRURITUS"], "injection site reaction"),
 "rash":              (r"\brash\w*|hives|urticaria|skin (breakout|irritation)", ["RASH", "URTICARIA"], "rash"),
 "pruritus":          (r"itch\w*|prurit\w*", ["PRURITUS"], "pruritus"),
 "hypersensitivity":  (r"allerg(y|ic)(?! and infectious)\w*|anaphyla\w*|hypersensitiv\w*|swollen (lips|throat|tongue)", ["HYPERSENSITIVITY", "ANAPHYLACTIC REACTION"], "hypersensitivity"),
 "oedema":            (r"(?<!marrow )(edema|oedema)|water retention|retaining water|swollen (ankles|feet|legs|hands)|puffy|bloat(ed|ing) (face|hands)", ["OEDEMA PERIPHERAL", "OEDEMA", "FLUID RETENTION"], "edema"),
 "arthralgia":        (r"joint pain\w*|arthralg\w*|joints? (ache|hurt)\w*|achy joints", ["ARTHRALGIA"], "arthralgia"),
 "myalgia":           (r"muscle (pain|ache)\w*|myalg\w*|sore muscles|body aches?", ["MYALGIA"], "myalgia"),
 "pain_extremity":    (r"leg pain|arm pain|pain in (my )?(legs?|arms?|feet|hands?)", ["PAIN IN EXTREMITY"], "pain in extremity"),
 "back_pain":         (r"back pain|back (ache|hurts)|lower back", ["BACK PAIN"], "back pain"),
 "muscle_spasms":     (r"cramp\w*|spasm\w*|twitch\w*", ["MUSCLE SPASMS"], "muscle cramps"),
 "paraesthesia":      (r"tingl\w*|numb(ness|ing)?\b|pins and needles|paresthes\w*|paraesthes\w*", ["PARAESTHESIA", "HYPOAESTHESIA"], "paresthesia"),
 "carpal_tunnel":     (r"carpal tunnel", ["CARPAL TUNNEL SYNDROME"], "carpal tunnel syndrome"),
 "hyperglycaemia":    (r"blood sugar (went|was|is) (up|high)|high blood sugar|hyperglyc\w*|glucose (went|was) up|insulin resistan\w*", ["HYPERGLYCAEMIA", "BLOOD GLUCOSE INCREASED"], "hyperglycemia"),
 "hypoglycaemia":     (r"low blood sugar|hypoglyc\w*|blood sugar (dropped|crashed|low)", ["HYPOGLYCAEMIA", "BLOOD GLUCOSE DECREASED"], "hypoglycemia"),
 "hypercalcaemia":    (r"high calcium|hypercalc(a)?emi\w*|calcium (was|went) (high|up)", ["HYPERCALCAEMIA", "BLOOD CALCIUM INCREASED"], "hypercalcemia"),
 "kidney_stone":      (r"kidney stones?|nephrolith\w*|renal calcul\w*", ["NEPHROLITHIASIS"], "nephrolithiasis"),
 "increased_appetite":(r"(super|so|very|extremely) hungry|increased appetite|appetite (went|is) (up|through the roof)|ravenous|hunger (pangs|spike)", ["INCREASED APPETITE"], "increased appetite"),
 "decreased_appetite":(r"no appetite|loss of appetite|appetite (gone|suppress\w*|went down)|not hungry", ["DECREASED APPETITE"], "decreased appetite"),
 "weight_gain":       (r"weight gain|gained (\d+ )?(lbs?|pounds|weight|kg)|put on weight", ["WEIGHT INCREASED"], "weight gain"),
 "diarrhoea":         (r"diarrh\w*|loose stool\w*|the runs", ["DIARRHOEA"], "diarrhea"),
 "constipation":      (r"constipat\w*", ["CONSTIPATION"], "constipation"),
 "abdominal_pain":    (r"stomach (pain|ache|cramp\w*)|abdominal pain|belly pain|gut pain|stomach ?ache", ["ABDOMINAL PAIN", "ABDOMINAL PAIN UPPER"], "abdominal pain"),
 "reflux":            (r"heartburn|reflux|gerd|acid indigestion", ["GASTROOESOPHAGEAL REFLUX DISEASE", "DYSPEPSIA"], "gastroesophageal reflux"),
 "hyperpigmentation": (r"dark(er|ened)? (spots|freckles|skin|moles?)|freckl\w*|new moles?|moles? (darken\w*|changed|grew)|hyperpigment\w*|tan(ning)? without sun", ["SKIN HYPERPIGMENTATION", "MELANOCYTIC NAEVUS", "PIGMENTATION DISORDER"], "hyperpigmentation"),
 "melanoma":          (r"melanoma", ["MALIGNANT MELANOMA"], "melanoma"),
 "priapism":          (r"priapism|erection (wouldn'?t|won'?t) go (away|down)|painful erection lasting", ["PRIAPISM"], "priapism"),
 "spontaneous_erection": (r"spontaneous erection\w*|random erection\w*|erections? out of nowhere", ["ERECTION INCREASED"], "spontaneous erection"),
 "libido_change":     (r"libido|sex drive|horn(y|iness)", ["LIBIDO INCREASED", "LIBIDO DECREASED"], "libido"),
 "gynecomastia":      (r"gyno\b|gynecomast\w*|gynaecomast\w*|puffy nipples?|sore nipples?", ["GYNAECOMASTIA"], "gynecomastia"),
 "hair_loss":         (r"hair loss|losing hair|hair (falling|thinning|shedding)|alopecia|shedding", ["ALOPECIA"], "alopecia"),
 "acne":              (r"\bacne|breakouts?|pimples?|zits?", ["ACNE"], "acne"),
 "vision":            (r"blurr\w* vision|vision (blur\w*|changes|problems)|seeing spots|visual disturbance", ["VISION BLURRED", "VISUAL IMPAIRMENT"], "blurred vision"),
 "tinnitus":          (r"tinnitus|ringing in (my )?ears", ["TINNITUS"], "tinnitus"),
 "cancer_growth":     (r"tumou?r(?!\w* necrosis)|cancer (growth|risk)|grow cancer|neoplas\w*", ["NEOPLASM", "NEOPLASM MALIGNANT"], "neoplasm"),
 "liver":             (r"liver (enzymes|values|damage|pain|injury|toxicity)|elevated (alt|ast)|hepatotox\w*|hepatitis|jaundice", ["HEPATIC ENZYME INCREASED", "ALANINE AMINOTRANSFERASE INCREASED", "LIVER INJURY"], "hepatotoxicity"),
 "thyroid":           (r"thyroid(itis| (disorder|dysfunction|issues|problems))|hypothyroid\w*|hyperthyroid\w*|tsh (went|was|is)", ["THYROID DISORDER", "HYPOTHYROIDISM"], "thyroid dysfunction"),
 "fever":             (r"fever\w*|febrile|chills|flu[- ]like", ["PYREXIA", "CHILLS", "INFLUENZA LIKE ILLNESS"], "fever"),
 "infection":         (r"abscess\w*|infect(ed|ion) (site|at)|cellulitis|staph", ["INJECTION SITE ABSCESS", "CELLULITIS", "INFECTION"], "infection abscess"),
 "lethargy_crash":    (r"crash(ed|ing)? hard|energy crash", ["LETHARGY"], "lethargy"),
 "emotional":         (r"irritab\w*|mood swings?|angry|rage|emotional", ["IRRITABILITY", "MOOD SWINGS", "AFFECT LABILITY"], "irritability"),
 "nightmares":        (r"vivid dreams?|nightmares?|weird dreams?|crazy dreams?", ["ABNORMAL DREAMS", "NIGHTMARE"], "abnormal dreams"),
}

SYMPTOMS = list(S)
_RX = {k: re.compile(r"\b(" + v[0] + r")", re.I) for k, v in S.items()}

def extract(text):
    """Return the set of symptom keys mentioned in a piece of text."""
    return {k for k, rx in _RX.items() if rx.search(text)}

def meddra(k): return S[k][1]
def pubmed_term(k): return S[k][2]
