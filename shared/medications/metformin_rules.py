# Frozen medication classification rules used in the manuscript.
# Inputs are drug names/BNF strings; no participant data are included.
import re
terms = {'metformin': '\\b(metformin|glucophage|glucient|diagemet|bolamyn|sukkarto|metabet|axpinet|yaltormin|meijumet|metuxtan|risidon|avandamet|competact|glubrava|janumet|efficib|ristfor|velmetia|jentadueto|komboglyze|vipdomet|vokanamet|eucreas|icandra|zomarist|synjardy|ebymect|xigduo)\\b', 'direct_renin_inhibitor': '\\b(aliskiren|rasilez|tekturna)\\b'}
pat = {k: re.compile(v, re.I) for k, v in terms.items()}
