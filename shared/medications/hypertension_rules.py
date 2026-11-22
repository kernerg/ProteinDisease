# Frozen medication classification rules used in the manuscript.
# Inputs are drug names/BNF strings; no participant data are included.
import re
terms = {'ACEi': 'captopril|enalapril|lisinopril|perindopril|ramipril|quinapril|fosinopril|trandolapril|cilazapril|imidapril|moexipril|zofenopril|capoten|innovace|zestril|carace|coversyl|tritace|accupro|staril|gopten|inhibace|tanatril|univasc|co.?zidocapt|zestoretic|carace.?plus|innozide|accuretic|coversyl.?plus|tritazide', 'ARB': 'losartan|valsartan|candesartan|irbesartan|telmisartan|olmesartan|eprosartan|azilsartan|cozaar|diovan|amias|aprovel|micardis|olmetec|teveten|edarbi|co.?aprovel|co.?diovan|cozaar.?comp|micardis.?plus|olmetec.?plus|exforge|sevikar|entresto', 'CCB': 'amlodipine|nifedipine|felodipine|lercanidipine|lacidipine|isradipine|nicardipine|nisoldipine|verapamil|diltiazem|adipine|adalat|coracten|adalat|amlong|amlostin|istin|plendil|zanidip|motens|lomir|cardene|securon|angitil|tildiem|adizem|dilzem|exforge|sevikar', 'beta_blocker': 'atenolol|bisoprolol|metoprolol|propranolol|carvedilol|nebivolol|labetalol|acebutolol|nadolol|oxprenolol|pindolol|celiprolol|betaxolol|timolol|tenormin|emcor|cardicor|lopresor|inderal|eucardic|nebilet|trandate|sectral|corgard|trasicor|visken|celectol|tenoret|kalten|co.?tenidone', 'diuretic': 'bendroflumethiazide|bendrofluazide|indapamide|chlortalidone|chlorthalidone|hydrochlorothiazide|hydroflumethiazide|cyclopenthiazide|metolazone|xipamide|furosemide|frusemide|bumetanide|torasemide|torsemide|spironolactone|eplerenone|amiloride|triamterene|navidrex|natrilix|hygroton|aprinox|centyl|lasix|burinex|torem|aldactone|inspra|moduretic|dyazide|co.?amilofruse|co.?amilozide|tenoret|co.?tenidone|co.?aprovel|co.?diovan|cozaar.?comp|micardis.?plus|olmetec.?plus|zestoretic|carace.?plus|innozide|accuretic|coversyl.?plus|tritazide', 'other_antihypertensive': 'doxazosin|prazosin|terazosin|indoramin|methyldopa|clonidine|moxonidine|hydralazine|minoxidil|aliskiren|cardura|hypovase|hytrin|baratol|aldomet|catapres|physiotens|apresoline|loniten|rasilez'}
patterns = {k: re.compile('\\b(?:' + v + ')\\b', re.I) for k, v in terms.items()}

def classify(name, bnf=''):
    if re.search('eye|ophthalm|drops|cream|ointment|scalp|topical|sotalol', name, re.I):
        return []
    if re.search('timolol|betaxolol|minoxidil', name, re.I) and (not re.search('tablet|capsule|oral|loniten', name, re.I)):
        return []
    if re.sub('[^0-9]', '', bnf).startswith(('11', '13')):
        return []
    found = {k for k, p in patterns.items() if p.search(name)}
    b = re.sub('[^0-9]', '', bnf)
    for prefix, k in [('02050501', 'ACEi'), ('02050502', 'ARB'), ('020400', 'beta_blocker'), ('020602', 'CCB'), ('020201', 'diuretic'), ('020202', 'diuretic'), ('020203', 'diuretic'), ('020204', 'diuretic')]:
        if b.startswith(prefix):
            found.add(k)
    return sorted(found)
