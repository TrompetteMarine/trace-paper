"""numbers_v9.py -- writes numbers_v9.tex: every computed number of the text, each read from a replay output.

Sources: the JSON outputs of the replay scripts in this folder, and tendate_out.txt.
Rounding. A number is rounded to the digits shown, in one of three directions, recorded beside it:
  near  the nearest value (a point value);
  down  towards minus infinity (a lower bound, or the lower end of an enclosure);
  up    towards plus infinity (an upper bound, or the upper end of an enclosure).
The ends of a range of turn limits over which a statement is guaranteed are rounded into the range: its lower end
up and its upper end down. An enclosure of a value is rounded outward.
  python3 replay/numbers_v9.py           write numbers_v9.tex
  python3 replay/numbers_v9.py --check   require numbers_v9.tex to equal what this script writes
Plain Python 3; no packages.
"""
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CR = json.load(open(os.path.join(HERE, 'crossing13_out.json')))
TS = json.load(open(os.path.join(HERE, 'term_structure_out.json')))
TT = json.load(open(os.path.join(HERE, 'two_terminals_out.json')))
TD = open(os.path.join(HERE, 'tendate_out.txt')).read()

rows = []


def num(key, value, d, source, mode='near'):
    q = 10 ** d
    if mode == 'down':
        value = math.floor(value * q + 1e-9) / q
    elif mode == 'up':
        value = math.ceil(value * q - 1e-9) / q
    else:
        assert mode == 'near'
    s = ('%.' + str(d) + 'f') % value
    rows.append((key, s, source + ' [%s]' % mode))


def rawnum(key, s, source):
    rows.append((key, s, source))


# ------------------------------------------------------------------ the constructed crossing
num('crShare', CR['pc1_share'][0], 0, 'crossing13: PC1 share at visit 1')
assert CR['pc1_share'][0] == CR['pc1_share'][-1]
num('crOrigShare', CR['followed_share'][-1], 0, 'crossing13: followed loading share at visit 13')
num('crThird', CR['shares']['1:3'], 0, 'crossing13: rank-3 share, every visit')
num('crAngNew', CR['step_7_8']['to_8:1'], 0, 'crossing13: 7:1 to 8:1')
num('crAngOld', CR['step_7_8']['to_8:2'], 0, 'crossing13: 7:1 to 8:2')
num('crTurnA', CR['turns_followed'][10], 0, 'crossing13: turn 11:2 to 12:2')
num('crTurnB', CR['turns_followed'][11], 0, 'crossing13: turn 12:2 to 13:2')
num('crTurnEarly', CR['turns_followed'][0], 0, 'crossing13: turn per visit, visits 1 to 11')
assert all(abs(t - CR['turns_followed'][0]) < 1e-9 for t in CR['turns_followed'][:10])
num('crShortcut', CR['shortcut_11_13'], 0, 'crossing13: turn 11:2 to 13:2')
num('crB', CR['B_fy'], 0, 'crossing13: B(1:1, 13:2)')
num('crEndTrue', CR['endpoint']['1:1_13:2'], 0, 'crossing13: 1:1 to 13:2 directly')
num('crEndRank', CR['endpoint']['1:1_13:1'], 0, 'crossing13: 1:1 to 13:1 directly')
rawnum('crEligible', str(CR['eligible_edge_count']), 'crossing13: eligible edges, visit cap 2')
rawnum('crAdmissible', str(len(CR['admissible_edges'])), 'crossing13 and datadriven: admissible edges, the same at every limit in [14, 26)')
c12 = [c for c in CR['followed_classes'] if c['label'] == '12:2'][0]
num('crBypass', c12['A'], 0, 'crossing13: A of 12:2')
assert c12['class'] == 'compulsory'
et = CR['eigentrail_0_3_0']['original']
assert et[0] == 'agreed'
rawnum('crET', '%.14f' % et[1], 'crossing13 --eigentrail: EigenTrail 0.3.0 point-mode bottleneck to 13:2')
# the controlled change
R = CR['rotation']
assert R['same_matching'] and R['same_eigenvalues']
num('rotPhi', R['phi'], 0, 'crossing13: rotation of visit 11')
num('rotIn', R['turn_10_11'], 0, 'crossing13 rotated: turn 10:2 to 11:2')
num('rotMid', R['turn_11_12'], 0, 'crossing13 rotated: turn 11:2 to 12:2')
num('rotBypass', R['turn_11_13'], 0, 'crossing13 rotated: turn 11:2 to 13:2 = A of 12:2')
r12 = [c for c in R['followed_classes'] if c['label'] == '12:2'][0]
assert r12['class'] == 'optional' and abs(r12['A'] - R['turn_11_13']) < 1e-9
W = CR['rotation_window_analytic']
num('rotWinLo', W['optional_closed_interval'][0], 0, 'crossing13: optional window, lower end (analytic, checked on a grid)')
num('rotWinHi', W['optional_closed_interval'][1], 0, 'crossing13: optional window, upper end')
num('matchLo', W['matching_open_interval'][0], 0, 'crossing13: matching unchanged, lower end (open)')
num('matchHi', W['matching_open_interval'][1], 0, 'crossing13: matching unchanged, upper end (open)')
assert CR['rotation_scan']['matching_identical_min'] == W['matching_open_interval'][0]
assert CR['rotation_scan']['matching_identical_max'] == W['matching_open_interval'][1]

# ------------------------------------------------------------------ the Treasury application
m = TS['main']
names = m['names']
k = {n: i for i, n in enumerate(names)}
rawnum('tsBlocks', str(len(names)), 'term_structure: number of three-year blocks')
num('tsB', m['B_fy'], 1, 'term_structure: B(1952-54:1, 1988-90:1), visit cap 2')
num('tsDirect', m['direct'], 1, 'term_structure: direct turn, first to last block')
num('tsCut', m['cut_min_turn'], 1, 'term_structure: least turn leaving the set reached within 20 deg', 'down')
assert m['cut_last_dates'] == ['1952-1954', '1955-1957', '1958-1960']
rowsd = {r['name']: r for r in m['rows'] if r['rank'] == 1}
num('tsAfiftyeight', rowsd['1958-1960']['A'], 1, 'term_structure: A of 1958-60:1')
num('tsAsixtyfour', rowsd['1964-1966']['A'], 1, 'term_structure: A of 1964-66:1')
num('tsMsixtyone', rowsd['1961-1963']['M'], 1, 'term_structure: M of 1961-63:1')
assert rowsd['1961-1963']['A'] == m['B_fy'] and rowsd['1958-1960']['M'] == m['B_fy']
assert rowsd['1964-1966']['M'] == m['B_fy']
upper = min(rowsd['1958-1960']['A'], rowsd['1964-1966']['A'], rowsd['1961-1963']['M'])
num('tsUpper', upper, 2, 'term_structure: upper end of the interval with two compulsory blocks and one absent (inward)', 'down')
assert upper - float(rows[-1][1]) > 0
num('tsUpperExact', upper, 4, 'term_structure: A of 1964-66 = M of 1961-63')
num('tsUpperUp', upper, 2, 'term_structure: from this limit on 1964-66 is avoidable (inward lower end)', 'up')
num('tsBlo', m['B_fy'], 2, 'term_structure: B as the lower end of a guaranteed range (inward)', 'up')
num('tsBtwo', m['B_fy'], 2, 'term_structure: B(f,y), two decimals')
num('tsDirectTwo', m['direct'], 2, 'term_structure: direct turn, two decimals')
t = m['adjacent_pc1_turns']
num('tsJumpIn', t[k['1958-1960']], 1, 'term_structure: adjacent turn 1958-60 to 1961-63')
num('tsJumpOut', t[k['1961-1963']], 1, 'term_structure: adjacent turn 1961-63 to 1964-66')
num('tsShareLo', 100 * min(s[0] for s in m['shares']), 1, 'term_structure: smallest PC1 share')
num('tsShareHi', 100 * max(s[0] for s in m['shares']), 1, 'term_structure: largest PC1 share')
num('tsOneMonth', m['pc1'][k['1961-1963']][0], 2, 'term_structure: 1-month weight, 1961-63 first loading')
num('tsReachFiftyeight', m['reach_profile'][k['1958-1960']], 1, 'term_structure: B to 1958-60:1')
num('tsReachFiftyfive', m['reach_profile'][k['1955-1957']], 1, 'term_structure: B to 1955-57:1')
num('tsGapLo', min(m['gaps12']), 1, 'term_structure: smallest ratio of the first two eigenvalues', 'down')
assert m['route'][1] == '1958-1960:1' and m['route'][2] == '1964-1966:1'
S = TS['sensitivity']
num('tsLthreeB', S['L3']['B_fy'], 1, 'term_structure: B, visit cap 3')
num('tsLoneB', S['L1']['B_fy'], 1, 'term_structure: B, visit cap 1')
num('tsBillsB', S['bills_L2']['B_fy'], 1, 'term_structure: B, bills only')
num('tsTwentyfourB', S['blocks24_L2']['B_fy'], 1, 'term_structure: B, 24-month blocks, visit cap 2')
num('tsTwentyfourLthreeB', S['blocks24_L3']['B_fy'], 1, 'term_structure: B, 24-month blocks, visit cap 3')
num('tsTwoDirect', S['blocks24_L2']['direct'], 2, 'term_structure: direct turn, 24-month blocks')
num('tsTwoBtwo', S['blocks24_L2']['B_fy'], 2, 'term_structure: B, 24-month blocks, visit cap 2, two decimals')
et = TS['eigentrail_0_3_0']
assert et[0] == 'excluded'
rawnum('tsET', '%.6f' % et[1], 'term_structure --eigentrail: EigenTrail 0.3.0 point-mode bottleneck')

# ------------------------------------------------------------------ earlier audited numbers
assert re.search(r'10:1  direct exclusion \[37\.71, 46\.29\]', TD)
assert 'upper 19.135663070299714' in TD and 'lower 9.714397068903248' in TD
assert 'excluded    lower 57.714397068902684 upper 66.28560293109672' in TD
rawnum('tdUpper', '19.135664', 'tendate_eigentrail: upper bottleneck to 10:1, lag cap 2, rounded up')
rawnum('tdLower', '9.714397', 'tendate_eigentrail: lower bottleneck, rounded down')
assert 9.714397 <= 9.714397068903248 and 19.135663070299714 <= 19.135664     # the printed bracket contains the computed one
rawnum('tdBound', '9.568', 'half of tdUpper: group bound at log-gap log 2, rho = 0.1')
assert abs(19.135663070299714 / 2 - 9.568) < 5e-4
rawnum('tdDirLo', '37.71', 'tendate_eigentrail: direct comparison, lower end')
rawnum('tdDirHi', '46.29', 'tendate_eigentrail: direct comparison, upper end')
rawnum('tdPCtwoLo', '57.71', 'tendate_eigentrail: 10:2 line_only lower')
rawnum('tdPCtwoHi', '66.29', 'tendate_eigentrail: 10:2 line_only upper')
assert abs(TT['3']['B_6_2'] - 36) < 1e-9 and abs(TT['4']['B_6_1'] - 18) < 1e-9
rawnum('ttStep', '18', 'two_terminals: turn per date')
rawnum('ttCapThree', '36', 'two_terminals: B(f, 6:2) at visit cap 3')

# ------------------------------------------------------------------ the reflection, the bounds, the release
FL = json.load(open(os.path.join(HERE, 'tailflip13_out.json')))
UN = json.load(open(os.path.join(HERE, 'uncertain13_out.json')))
GE = json.load(open(os.path.join(HERE, 'geometry_out.json')))
FA = json.load(open(os.path.join(HERE, 'family_out.json')))
# the reflected crossing (Proposition 4)
assert FL['matching_identical'] and FL['max_eigenvalue_change'] == 0 and FL['cap1']['all_thresholds_identical']
num('flLineBefore', FL['followed_line_13_deg'][0], 0, 'tailflip13: followed line at visit 13, original')
num('flLineAfter', FL['followed_line_13_deg'][1], 0, 'tailflip13: followed line at visit 13, reflected')
num('flLineTwelve', FL['followed_line_12_deg'][1], 0, 'tailflip13: followed line at visit 12')
sk = [e for e in FL['spanning_edges_cap2'] if e['edge'] == '11:2-13:2'][0]
num('flSkip', sk['after'], 0, 'tailflip13: turn 11:2 to 13:2 after the reflection')
assert abs(sk['before'] - CR['shortcut_11_13']) < 1e-9
num('flB', FL['cap2']['flipped']['B_fy'], 0, 'tailflip13: B(1:1, 13:2) after the reflection')
num('flDirect', FL['direct'][1], 0, 'tailflip13: direct turn 1:1 to 13:2 after the reflection')
r12 = FL['cap2']['flipped']['rows']['12:2']
assert r12[2] == 'optional' and FL['cap2']['original']['rows']['12:2'][2] == 'compulsory'
num('flBypass', r12[1], 0, 'tailflip13: A of 12:2 after the reflection')
r11 = FL['cap2']['flipped']['rows']['11:2']
num('flElevenM', r11[0], 0, 'tailflip13: M of 11:2 after the reflection')
num('flElevenA', r11[1], 0, 'tailflip13: A of 11:2 after the reflection')
assert FA['crossing_flip13']['check_ii']['classes_equal'][0] == FA['crossing_flip13']['check_ii']['classes_equal'][1]
# the crossing under stipulated regions (Proposition 5)
num('unSep', UN['rho_sep'], 4, 'uncertain13: rho_sep, half the least log-gap (bounds a range of rho: inward)', 'down')
num('unRhoC', UN['rho_c'], 4, 'uncertain13: certified compulsory at 20 deg for every rho up to this (inward)', 'down')
assert UN['rho_c'] == UN['rho_M']
num('unRhoA', UN['rho_A'], 4, 'uncertain13: radius at which the lower bound on A of 12:2 reaches 20 deg (approximate)')
num('unRhoAin', UN['rho_A'], 4, 'uncertain13: the lower bound on A of 12:2 exceeds 20 deg for every rho up to this (inward)', 'down')
z = UN['rho_0.02']['rows']['12:2']
num('unMlo', z['M'][0], 2, 'uncertain13: rho 0.02, lower bound on M of 12:2 (enclosure)', 'down')
num('unMhi', z['M'][1], 2, 'uncertain13: rho 0.02, upper bound on M of 12:2 (enclosure)', 'up')
num('unAlo', z['A'][0], 2, 'uncertain13: rho 0.02, lower bound on A of 12:2 (enclosure)', 'down')
num('unAhi', z['A'][1], 2, 'uncertain13: rho 0.02, upper bound on A of 12:2 (enclosure)', 'up')
num('unCertLo', z['M'][1], 2, 'uncertain13: certified compulsory from M+ (inward)', 'up')
num('unCertHi', z['A'][0], 2, 'uncertain13: certified compulsory below A- (inward)', 'down')
assert float(rows[-1][1]) < z['A'][0] and float(rows[-2][1]) >= z['M'][1]
assert z['class'] == 'compulsory'
oth = [r for v, r in UN['rho_0.02']['rows'].items() if v != '12:2']
assert all(r['class'] == 'optional' for r in oth)
num('unOptHi', max(max(r['M'][1], r['A'][1]) for r in oth), 2,
    'uncertain13: rho 0.02, certified optional from this limit on (inward)', 'up')
sm = UN['sampling']
assert sm['0.02']['contradictions'] == 0 and sm['0.05']['contradictions'] == 0
rawnum('unSampleN', str(sm['0.02']['sequences']), 'uncertain13: sequences sampled per radius')

# the release's own outputs
wt = FA['treasury_main']['check_ii']['widest_enclosure']
rawnum('faTreasuryWidth', '%.0f\\times10^{%d}' % (wt / 10 ** math.floor(math.log10(wt)), math.floor(math.log10(wt))),
       'family_from_eigentrail: widest point-mode enclosure, Treasury (degrees)')
assert FA['treasury_main']['check_ii']['widest_enclosure'] < 1e-4
co = FA['treasury_main']['conditioning']
ce = math.floor(math.log10(co['largest_condition_number']))
rawnum('faCond', '%.1f\\times10^{%d}' % (co['largest_condition_number'] / 10 ** ce, ce),
       'family_from_eigentrail: largest condition number of a Treasury block')
assert 0 < float(co['rank1_residual_bound_deg']) < 1e-13
rawnum('faResid', '10^{-13}', 'family_from_eigentrail: residual bound on the rank-1 eigenvectors, Treasury (bound)')
assert max(FA[k]['check_ii']['worst_abs_diff'] for k in ('crossing', 'crossing_flip13', 'two_terminals')) < 1e-11
rawnum('faAgree', '10^{-11}', 'family_from_eigentrail: largest difference, crossing, reflection, two terminals (bound)')
# route lengths, tie margins and base rates
num('geTsLeast', GE['treasury']['least']['%.4f' % GE['treasury']['B']]['least_length'], 2,
    'geometry: least length of a route of cost at most B, Treasury (a lower bound on every such length)', 'down')
rawnum('geTsSteps', str(GE['treasury']['least']['%.4f' % GE['treasury']['B']]['steps']), 'geometry: its steps')
assert abs(GE['treasury']['least']['30.0000']['least_length'] - GE['treasury']['least']['%.4f' % GE['treasury']['B']]['least_length']) < 1e-9
num('geCrLeast', GE['crossing']['least_length_20'], 0, 'geometry: least length of a history of least cost, crossing (same admissible graph on [14, 26))')
mg = GE['crossing_margins']
num('geDH', mg[6]['dH'], 3, 'geometry: shape distance, visits 7 and 8')
me = math.floor(math.log10(mg[6]['m']))
rawnum('geMarginSeven', '%.1f\\times10^{%d}' % (math.floor(mg[6]['m'] / 10 ** me * 10) / 10, me),
       'geometry: margin m, ranks 1-2, visits 7 to 8 (lower end of an enclosure) [down]')
num('geGapSeven', mg[6]['g'], 4, 'geometry: least log-gap on the geodesic, visits 7 to 8 (upper end)', 'up')
num('geMarginOther', min(r['m'] for i, r in enumerate(mg) if i != 6), 3, 'geometry: least margin at the other steps (a lower bound)', 'down')
num('geGapNeeded', GE['rank1_follow_7_8']['gap_needed'], 4, 'geometry: gap needed for an 89 deg turn on a shortest path (an upper bound)', 'up')
num('geBaseThree', 100 * GE['base_rates']['p3_eps20'], 1, 'geometry: base rate, p = 3, 20 deg (percent)')
b10 = GE['base_rates']['p10_eps20']
rawnum('geBaseTen', '%.1f\\times10^{%d}' % (b10 / 10 ** math.floor(math.log10(b10)), math.floor(math.log10(b10))),
       'geometry: base rate, p = 10, 20 deg')
bd = GE['base_rates']['p10_direct']
rawnum('geBaseTsDirect', '%.1f\\times10^{%d}' % (bd / 10 ** math.floor(math.log10(bd)), math.floor(math.log10(bd))),
       'geometry: base rate, p = 10, at the Treasury direct turn')

# the random checks of Supplement S2.7
def thou(n):
    s_, out_ = '%d' % n, ''
    while len(s_) > 3:
        out_, s_ = '{,}' + s_[-3:] + out_, s_[:-3]
    return s_ + out_


def sci(x):
    e = math.floor(math.log10(x))
    return '%.0f\\times10^{%d}' % (x / 10 ** e, e)


PC = json.load(open(os.path.join(HERE, 'proposition_checks_out.json')))
r, b, l, bt, ch = PC['reflection'], PC['bounds'], PC['length'], PC['between'], PC['chance']
assert r['verdict'] == b['verdict'] == l['verdict'] == bt['verdict'] == ch['verdict'] == 'holds'
assert r['matching_identical'][0] == r['matching_identical'][1]
assert r['visit_cap_one_thresholds_identical'][0] == r['visit_cap_one_thresholds_identical'][1]
rawnum('unSampleChecks', thou(sm['0.02']['certified_checks']), 'uncertain13: certified verdicts checked at rho 0.02')
rawnum('pcFlipN', thou(r['instances']), 'proposition_checks: reflection, random sequences')
fw = r['max_abs_cos_change_on_pairs_not_spanning_k']
fe = math.floor(math.log10(fw))
rawnum('pcFlipWorst', '%d\\times10^{%d}' % (math.ceil(fw / 10 ** fe), fe),
       'proposition_checks: largest change of an overlap that Proposition 4 keeps (an upper bound) [up]')
rawnum('pcFlipMoved', thou(r['instances_with_a_spanning_turn_changed_by_more_than_1deg']),
       'proposition_checks: sequences with a spanning turn changed by more than 1 deg')
rawnum('pcFlipMatch', thou(r['matching_identical'][1]), 'proposition_checks: sequences for which matching was compared')
rawnum('pcFlipCapOne', thou(r['visit_cap_one_thresholds_identical'][1]),
       'proposition_checks: sequences for which visit-cap-one thresholds were compared')
rawnum('pcBoundsN', thou(b['graphs']), 'proposition_checks: bounds, random graphs')
rawnum('pcBoundsCert', thou(b['certified_verdicts']), 'proposition_checks: certified verdicts checked')
rawnum('pcBoundsRef', thou(b['refuted_verdicts']), 'proposition_checks: refuted verdicts checked')
rawnum('pcLengthN', thou(l['graphs']), 'proposition_checks: length, random graphs')
rawnum('pcBetweenN', thou(bt['pairs']), 'proposition_checks: between dates, random pairs')
rawnum('pcBetweenPaths', thou(bt['paths']), 'proposition_checks: between dates, random paths')
num('pcBetweenRatio', bt['largest_rotation_over_bound'], 2, 'proposition_checks: largest turn over the bound of (d)', 'up')
cm = PC['crossing_margins']
assert abs(cm['g1_7to8'] - GE['crossing_margins'][6]['g']) < 1e-6
assert abs(cm['min_m1_other_steps'] - min(x['m'] for i, x in enumerate(GE['crossing_margins']) if i != 6)) < 1e-6

# ------------------------------------------------------------------ signed transitions, the 1985 break, region checks
SG = json.load(open(os.path.join(HERE, 'signed13_out.json')))
assert SG['verdict'] == 'holds'
num('sgBefore', SG['followed_entry_before'], 4, 'signed13: |R_11 R_12| followed entry, crossing (cos 26)')
num('sgAfter', SG['followed_entry_after'], 4, 'signed13: the same after the reflection (cos 2)')
BK = json.load(open(os.path.join(HERE, 'break1985_out.json')))
assert BK['every_class_same']
d = BK['designs']
assert d['main']['change'] == 0 and d['bills_L2']['change'] == 0 and d['L1']['change'] == 0 and d['blocks24_L3']['change'] == 0
num('brkLthree', abs(d['L3']['change']), 2, 'break1985: change of B, visit cap 3')
num('brkTwo', abs(d['blocks24_L2']['change']), 2, 'break1985: change of B, two-year blocks, visit cap 2')
num('brkMax', BK['largest_change_of_B'], 2, 'break1985: largest change of B (an upper bound)', 'up')
CC = json.load(open(os.path.join(HERE, 'carried_checks_out.json')))
assert CC['verdict'] == 'holds'
rawnum('ccGroupN', thou(CC['a_group_bound']['lines_checked']), 'carried_checks: lines checked against the group bound')
num('ccGroupRatio', CC['a_group_bound']['largest_angle_over_bound'], 2, 'carried_checks: largest angle over the group bound', 'up')
num('ccConeRatio', CC['b_identified_cone']['largest_angle_over_thetastar'], 3, 'carried_checks: largest angle over theta*', 'up')
num('ccKS', CC['c_gaussian_pivot']['ks_statistic'], 3, 'carried_checks: two-sample KS statistic, pivot', 'up')
num('ccKScrit', CC['c_gaussian_pivot']['critical_0_001'], 3, 'carried_checks: its 0.001 critical value', 'down')
num('ccWitness', CC['d_seven_dates']['largest_distance_second_sequence'], 4, 'carried_checks: seven dates, largest Thompson distance (bound)', 'up')
num('ccLimitFar', CC['e_bound_over_cone']['limit_large_gap'], 2, 'carried_checks: 2/(1+exp(-rho)) at rho = 0.1')

# ------------------------------------------------------------------ v4: numbers added in the fourth revision
# rho_*: the radius at which the upper bound on M of 12:2 reaches 20 deg; uncertain13 brackets it to 1e-6 from
# below (rho_M), and every value of the bracket rounds to the same five decimals.
num('unRhoStar', UN['rho_M'], 5, 'uncertain13: rho_*, upper bound on M of 12:2 reaches 20 deg (approximate)')
assert ('%.5f' % UN['rho_M']) == ('%.5f' % (UN['rho_M'] + 1e-6))
# the two-point bound of Corollary 1: the bypass threshold of 12:2 is 26 deg in the crossing and 2 deg after the
# reflection, while the spectra and the unsigned adjacent overlaps agree (Proposition 4)
idSpan = c12['A'] - r12[1]
num('idSpan', idSpan, 0, 'crossing13 and tailflip13: A of 12:2, crossing minus reflection (lower bound)', 'down')
num('idHalf', idSpan / 2, 0, 'crossing13 and tailflip13: half of it, the least worst-case error (lower bound)', 'down')
PO = json.load(open(os.path.join(HERE, 'pc1_control_out.json')))
assert PO['all_reproduced']
assert sum(1 for k in PO if k != 'all_reproduced') == 6          # the six designs of Table 1, all reproduced
ED = json.load(open(os.path.join(HERE, 'edges13_out.json')))
assert abs(ED['crossing']['11:2'] - CR['shortcut_11_13']) < 1e-5 and ED['crossing_span_12_sorted'][0] == ED['crossing']['11:2']
num('edElevenOne', ED['crossing']['11:1'], 0, 'edges13: turn 11:1 to 13:2 (spans visit 12)')
num('edElevenThree', ED['crossing']['11:3'], 0, 'edges13: turn 11:3 to 13:2 (spans visit 12)')
num('edTwelveOther', ED['crossing_other_visit12_min'], 0, 'edges13: least turn into 13:2 from another loading of visit 12 (lower bound)', 'down')

# ------------------------------------------------------------------ v5: the final read
# at rho = 0.05 no interior loading of the crossing has a certified class at 20 deg, yet the bounds refute the
# compulsory and optional classes of some loadings (Supplement S7's wording)
U5 = UN['rho_0.05']
assert U5['certified'] == 0 and sm['0.05']['certified_checks'] == 0 and sm['0.05']['contradictions'] == 0
assert U5['with_refuted'] == U5['refuted_compulsory_and_optional'] > 0
rawnum('unFiveRows', str(U5['rows']), 'uncertain13: interior loadings of the crossing')
rawnum('unFiveRefuted', str(U5['with_refuted']), 'uncertain13: rho 0.05, loadings whose compulsory and optional classes are refuted at 20 deg')
num('unFiveTwoThree', U5['M_2:3'][0], 2, 'uncertain13: rho 0.05, lower bound on the through-threshold of 2:3 (a lower bound)', 'down')

# ------------------------------------------------------------------ v9: angles as optimal values (no declared limit)
DD = json.load(open(os.path.join(HERE, 'datadriven_out.json')))
DR = json.load(open(os.path.join(HERE, 'datadriven_regions_out.json')))
c2 = DD['crossing']['cap2']
assert c2['family']['B'] == 14.0 and c2['window'] == [14.0, 64.0] and c2['window_nonempty']
assert c2['ranks'] == [1] * 6 + [2] * 6 == DD['crossing']['cap1']['ranks'] == DD['crossing']['cap3']['ranks']
assert DD['crossing']['cap1']['family']['B'] == 14.0 == DD['crossing']['cap3']['family']['B']
assert c2['family']['needed'] == [{'v': '12:2', 'M': 14.0, 'A': 26.0}] and c2['next_turn_above_B'] == 26.0
assert len(set(c2['admissible'].values())) == 1 and c2['admissible']['14'] == len(CR['admissible_edges']), 'same admissible graph on [14, 26)'
assert c2['family']['route'] == ['%d:1' % i for i in range(1, 8)] + ['%d:2' % i for i in range(8, 14)]
num('ddWinHi', c2['window'][1], 0, 'datadriven: crossing, upper end of the window of the lineage, visit cap 2')
num('ddWinWidth', c2['window'][1] - c2['window'][0], 0, 'datadriven: crossing, width of the window of the lineage')
num('ddWinHiOne', DD['crossing']['cap1']['window'][1], 0, 'datadriven: crossing, upper end of the window, visit cap 1')
num('ddWinHiThree', DD['crossing']['cap3']['window'][1], 0, 'datadriven: crossing, upper end of the window, visit cap 3')
num('ddMargin', c2['family']['needed'][0]['A'] - c2['family']['needed'][0]['M'], 0, 'datadriven: crossing, A - M of 12:2')
num('ddSkipEarly', DD['crossing']['turn_9_11'], 0, 'datadriven: crossing, turn 9:2 to 11:2')
num('ddSkipLo', abs(CR['turns_followed'][10] - CR['turns_followed'][11]), 0, 'crossing13: |turn 11:2-12:2 minus turn 12:2-13:2|, lower end of the skip interval')
assert abs(CR['turns_followed'][10] + CR['turns_followed'][11] - CR['shortcut_11_13']) < 1e-9, 'the skip attains the upper end of its interval'
ro = DD['rotation']
assert ro['formula_holds'] and ro['not_needed'] == [12.0, 13.0] and ro['grid'] == [-1.0, 50.0, 0.25]
num('ddRotMargin', ro['margin_at_8'], 0, 'datadriven: crossing rotated by 8 deg, A - M of 12:2')
rf = DD['reflected']
assert rf['family']['B'] == 2.0 and rf['family']['direct'] == 8.0
assert rf['family']['rows_11_12'] == [{'v': '11:2', 'M': 2.0, 'A': 14.0}, {'v': '12:2', 'M': 14.0, 'A': 2.0}]
# the five-date pair
for a in (13.5, 22.5):
    for p in (2, 3):
        f5 = DD['five']['a%g_p%d' % (a, p)]
        ob, wb = f5['out_and_back'], f5['wobble']
        assert f5['summaries_equal'] and ob['direct'] == wb['direct'] == 0.0
        assert (ob['B'], ob['M_2:1'], ob['A_2:1']) == (a, a, 2 * a) and (wb['B'], wb['M_2:1'], wb['A_2:1']) == (0.0, a, 0.0)
rawnum('fvA', '13.5', 'datadriven: the five-date pair, a (as in the experiment)')
# the crossing under stipulated regions: order of the bounds
gl = DD['crossing']['followed_log_gaps']
assert DR['gap_just_below'] > 0 and DD['regions']['order_certified_up_to'] < DR['rho_order'] < DD['regions']['first_not_certified']['rho']
num('ddRhoOrder', DR['rho_order'], 4, 'datadriven_regions: radius at which M+ of 12:2 meets A- (approximate)')
num('ddRhoOrderIn', DR['rho_order'] - 1e-6, 4, 'datadriven_regions: M+ < A- for every rho up to this (inward)', 'down')
num('ddRhoOrderAngle', (DR['M_hi_at_rho_order'] + DR['A_lo_at_rho_order']) / 2, 1, 'datadriven_regions: the two bounds where they meet')
num('ddMRise', DR['M_hi_at_rho_order'] - 14.0, 1, 'datadriven_regions: rise of M+ of 12:2 from rho = 0 to rho_order')
num('ddAFall', 26.0 - DR['A_lo_at_rho_order'], 1, 'datadriven_regions: fall of A- of 12:2 from rho = 0 to rho_order')
# Figure 3 and the chance benchmark
assert gl[6] == gl[7] == min(gl) and abs(gl[6] - math.log(4.9 / 4.3)) < 1e-8
num('geGapFirst', gl[0], 2, 'datadriven: exterior log-gap of the followed loading, visit 1')
num('geGapTie', gl[6], 2, 'datadriven: the same at visits 7 and 8')
num('geStretchRatio', math.sinh(gl[0] / 2) / math.sinh(gl[6] / 2), 0, 'datadriven: ratio of 1/(2 sinh(g/2)) at visits 7-8 and at visit 1', 'down')
br = DD['base_rates']
assert br['angle'] == 14.0
num('geBaseCrB', 100 * br['p3'], 1, 'datadriven: chance benchmark, p = 3, 14 deg (percent)')
bt = br['p10']
rawnum('geBaseCrBTen', '%.1f\\times10^{%d}' % (bt / 10 ** math.floor(math.log10(bt)), math.floor(math.log10(bt))),
       'datadriven: chance benchmark, p = 10, 14 deg')
# the Treasury blocks without a declared limit (Supplement)
tr = DD['treasury']
assert abs(tr['family']['B'] - TS['main']['B_fy']) < 1e-6 and tr['ranks'] == [1] * 12 and abs(tr['window'][0] - TS['main']['B_fy']) < 1e-6
num('ddTsWinHi', tr['window'][1], 2, 'datadriven: Treasury, upper end of the window of the lineage (inward)', 'down')
num('ddTsSixtyone', tr['dates'][2]['lo'], 1, 'datadriven: Treasury, least route cost of 1961-63:1')
assert tr['blocks'][3] == '1961-1963' and tr['dates'][2]['date'] == 4
nf = tr['family']['needed_first_loadings']
assert [x['v'] for x in nf] == ['3:1', '5:1'] and all(abs(x['M'] - TS['main']['B_fy']) < 1e-6 for x in nf)

# ------------------------------------------------------------------ v9: the numerical experiment (Section 7)
EX = os.path.join(HERE, 'experiment')
ER = json.load(open(os.path.join(EX, 'experiment_results.json')))
ES = json.load(open(os.path.join(EX, 'experiment_scores.json')))
RA = json.load(open(os.path.join(EX, 'radii.json')))['radii']
cells = ER['cells']
P1 = [c for c in cells if c['part'] == 1 and c['law'] == 'gauss']
T5 = [c for c in cells if c['part'] == 1 and c['law'] == 't5']
P2 = [c for c in cells if c['part'] == 2]
assert len(P1) == 24 and len(T5) == 4 and len(P2) == 12
sc = ES['scores']
rules = [k for k, v in sc.items() if isinstance(v, dict)]
assert len(rules) == 22 and all(sc[k]['held'] for k in rules) and sc['bounds_contain_sample_values'] is True
rawnum('mcRules', str(len(rules)), 'experiment_scores: prediction rules, all held')
rawnum('mcReps', thou(sum(c['n_rep'] for c in cells)), 'experiment_results: replications in all cells')
assert sum(c['n_rep'] for c in cells) == 73400


def sh(k, n):                                   # a share to three decimals, exact counts, halves up
    q = (2 * 1000 * k + n) // (2 * n)
    return '%d.%03d' % (q // 1000, q % 1000)


def cell(arm, p, T, K):
    return [c for c in P1 if (c['arm'], c['p'], c['T'], c['K']) == (arm, p, T, K)][0]


def gap(period):
    c = min(abs(2 * math.cos(2 * math.pi * (j + 0.5) / period)) for j in range(100))
    return math.log((6 + c) / (6 - c))


num('mcGapFast', gap(8), 2, 'experiment design: closest log-gap of the two patterns, fast exchange')
num('mcGapSlow', gap(20), 2, 'experiment design: closest log-gap of the two patterns, slow exchange')
rad = [RA['p%d_K%d_T%d' % (c['p'], c['K'], c['T'])] for c in P1]
assert all(abs(r - c['rho']) < 1e-12 for r, c in zip(rad, P1))
num('mcRadLo', min(rad), 3, 'radii: smallest calibrated radius of part 1', 'down')
num('mcRadHi', max(rad), 2, 'radii: largest calibrated radius of part 1', 'up')
ev = [c['TRACER']['event'] / c['n_rep'] for c in P1] + [c['event'] / c['n_rep'] for c in P2]
assert len(ev) == 36
num('mcCovLo', min(ev), 3, 'experiment: least frequency of the joint event, 36 Gaussian cells', 'down')
num('mcCovHi', max(ev), 3, 'experiment: largest frequency of the joint event', 'up')
assert all(c['TRACER']['false_certificates_on_event'] == 0 == c['TRACER']['false_certificates_off_event'] for c in P1 + T5)
assert all(c['false_certificates_on_event'] == 0 == c['false_certificates_off_event'] for c in P2)
hi = [c for c in P1 if c['K'] == 1000]
num('mcCertHiMin', min(c['TRACER']['all_dates_certified'] / c['n_rep'] for c in hi), 3,
    'experiment: least share certified at every date, K = 1000 (a lower bound)', 'down')
easy, hard = cell('fast', 3, 10, 1000), cell('slow', 10, 100, 1000)
for key, c in (('Fast', easy), ('Slow', hard)):
    n = c['TRACER']['last_certified']
    num('mcCw%sLo' % key, c['TRACER']['sum_last_window_low'] / n, 1, 'experiment: mean certified window at the last date, lower end')
    num('mcCw%sHi' % key, c['TRACER']['sum_last_window_high'] / n, 1, 'experiment: mean certified window at the last date, upper end')
mid = [c for c in P1 if c['K'] == 100]
frac = {(c['arm'], c['p'], c['T']): c['TRACER']['all_dates_certified'] / c['n_rep'] for c in mid}
assert frac[('fast', 10, 100)] == 0
num('mcCertMidThree', min(frac[('fast', 3, 10)], frac[('fast', 3, 100)]), 3,
    'experiment: least share certified at every date, fast, p = 3, K = 100 (a lower bound)', 'down')
assert all(v == 0 for k, v in frac.items() if k[0] == 'slow')
assert all(c['TRACER']['all_dates_certified'] == 0 for c in P1 if c['K'] == 10)
c = cell('fast', 10, 10, 100)
rawnum('mcCertMidFrac', sh(c['TRACER']['all_dates_certified'], c['n_rep']), 'experiment: certified at every date, fast, p = 10, T = 10, K = 100')
for c in P1:
    if not (c['arm'] == 'slow' and c['K'] == 10):
        assert c['MATCH']['wrong'] / c['n_dates'] < 0.001 and c['TRACE']['wrong'] / c['n_dates'] < 0.001
        assert c['TRACE']['lineage_window_nonempty'] / c['n_rep'] >= 0.999
for T, tag in ((10, 'Ten'), (100, 'Hun')):
    a, b = cell('slow', 3, T, 10), cell('slow', 10, T, 10)
    rawnum('mcMatch%sLo' % tag, sh(a['MATCH']['last_wrong'], a['n_rep']), 'experiment: matching wrong at the last date, slow, K = 10, p = 3')
    rawnum('mcMatch%sHi' % tag, sh(b['MATCH']['last_wrong'], b['n_rep']), 'experiment: the same, p = 10')
    rawnum('mcTrace%sLo' % tag, sh(a['TRACE']['last_wrong'], a['n_rep']), 'experiment: carried loading wrong at the last date, slow, K = 10, p = 3')
    rawnum('mcTrace%sHi' % tag, sh(b['TRACE']['last_wrong'], b['n_rep']), 'experiment: the same, p = 10')
    rawnum('mcEmpty%sLo' % tag, sh(a['n_rep'] - a['TRACE']['lineage_window_nonempty'], a['n_rep']), 'experiment: empty window of the lineage, slow, K = 10, p = 3')
    rawnum('mcEmpty%sHi' % tag, sh(b['n_rep'] - b['TRACE']['lineage_window_nonempty'], b['n_rep']), 'experiment: the same, p = 10')
    num('mcAuc%sLo' % tag, a['TRACE']['last_window_auc'], 3, 'experiment: AUC of the last window width, wrong against correct labels, slow, K = 10, p = 3')
    num('mcAuc%sHi' % tag, b['TRACE']['last_window_auc'], 3, 'experiment: the same, p = 10')
    if T == 100:      # undecided ties: the two least costs are equal and the carried loading is not defined
        num('mcAucHunLoTies', a['TRACE']['last_window_auc_with_ties'], 3, 'experiment: the AUC as first computed, ties counted with the correct labels, slow, K = 10, T = 100, p = 3')
        num('mcAucHunHiTies', b['TRACE']['last_window_auc_with_ties'], 3, 'experiment: the same, p = 10')
        rawnum('mcTieHunLo', sh(a['TRACE']['last_none'], a['n_rep']), 'experiment: no label at the last date (tie of the two least costs), slow, K = 10, T = 100, p = 3')
        rawnum('mcTieHunHi', sh(b['TRACE']['last_none'], b['n_rep']), 'experiment: the same, p = 10')
assert all(c['TRACE']['last_none'] == 0 for c in P1 if not (c['arm'] == 'slow' and c['K'] == 10 and c['T'] == 100))
low = [c for c in P1 if c['K'] == 10 and c['law'] == 'gauss']          # 1280 recordings per date
assert len(low) == 8 and all(c['m'] == 1280 and c['TRACER']['all_dates_certified'] == 0 for c in low)
num('mcCertDatesLowMax', max(c['TRACER']['certified_dates'] / c['n_dates'] for c in low), 3,
    'experiment: largest share of later dates certified with 1280 recordings (slow, p = 3, T = 10: 1831 of 18000)', 'up')
assert max(low, key=lambda c: c['TRACER']['certified_dates'] / c['n_dates'])['TRACER']['certified_dates'] == 1831
aucs = list(ES['auc'].values())
assert len(aucs) == 30
num('mcAucDev', max(abs(x - 0.5) for x in aucs), 3, 'experiment: largest |AUC - 1/2| of the five summaries (an upper bound)', 'up')
oa = list(ES['oracle_accuracy'].values())
num('mcOracleLo', min(oa), 3, 'experiment: least accuracy of the oracle classifier', 'down')
num('mcOracleHi', max(oa), 3, 'experiment: largest accuracy of the oracle classifier', 'up')
num('mcOrderTen', min(c['order_is_population'] / c['n_rep'] for c in P2 if c['K'] == 10), 3,
    'experiment: order of the sample thresholds is the population order, K = 10 (a lower bound)', 'down')
assert all(c['order_is_population'] == c['n_rep'] for c in P2 if c['K'] >= 100)
assert all(c['order_certified'] == c['n_rep'] for c in P2 if c['K'] == 1000)
num('mcStudentHi', max(c['TRACER']['event'] / c['n_rep'] for c in T5), 3, 'experiment: largest frequency of the event, Student arm (an upper bound)', 'up')

# Table 1: one row per (exchange, T, n), p = 3 then p = 10
trows = []
for arm in ('fast', 'slow'):
    for T in (10, 100):
        for K in (10, 100, 1000):
            parts = ['%s & %d & %s' % (arm if (T, K) == (10, 10) else '', T, thou(128 * K))]
            for p in (3, 10):
                c = cell(arm, p, T, K)
                n = c['n_rep']
                parts.append('%s & %s & $[%.1f,\\,%.1f)$ & %s' % (
                    sh(c['MATCH']['last_wrong'], n), sh(c['TRACE']['last_wrong'], n),
                    c['TRACE']['sum_eps_lo'] / n, c['TRACE']['sum_eps_hi'] / n, sh(c['TRACER']['all_dates_certified'], n)))
            trows.append(' & '.join(parts) + '\\\\')
        if not (arm == 'slow' and T == 100):
            trows.append('\\addlinespace[2pt]')
ttext = '\n'.join(trows) + '\n'
tpath = os.path.join(HERE, '..', 'data', 'experiment_table.tex')
if '--check' in sys.argv:
    assert open(tpath).read() == ttext, 'data/experiment_table.tex differs'
else:
    open(tpath, 'w').write(ttext)


# ------------------------------------------------------------------ v9: checks of the bridge (Supplement S3)
GB = json.load(open(os.path.join(HERE, 'geometry_bridge_out.json')))
ga = GB['G1.a']
assert all(ga[k]['violations'] == 0 for k in ('segments', 'flows', 'rotations'))
assert (ga['segments']['n'], ga['flows']['n'], ga['rotations']['n']) == (1500, 1000, 500)
assert abs(ga['rotations']['largest_ratio'] - 1.0) < 1e-6
rawnum('gbTies', str(ga['cases_with_a_tie_inside_the_block']), 'geometry_bridge: paths with a tie inside the block')
num('gbFlowRatio', max(ga['segments']['largest_ratio'], ga['flows']['largest_ratio']), 2,
    'geometry_bridge: largest turn over bound, segments and flows (an upper bound)', 'up')
assert GB['G1.c']['n'] == 3000 == GB['G1.f']['n'] and GB['G1.c']['violations'] == 0 == GB['G1.f']['violations']
num('gbBallRatio', GB['G1.c']['largest_ratio'], 2, 'geometry_bridge: largest ratio, ball form (an upper bound)', 'up')
num('gbTwoRatio', GB['G1.f']['largest_ratio'], 2, 'geometry_bridge: largest ratio, two-point form (an upper bound)', 'up')
assert GB['G1.b']['pass_length_1e-6'] and GB['G2']['violations_G2a'] == 0 == GB['G2']['violations_G2b']
assert GB['G3']['violations_G3a'] == 0 == GB['G3']['violations_G3b'] == GB['G3']['violations_speed'] and GB['G3']['pass_fisher']
assert GB['G4']['pass_1e-10']

# ------------------------------------------------------------------ v9: the experiment's tables of the Supplement
MG = json.load(open(os.path.join(EX, 'margins.json')))


def wr(name, lines):
    text = '\n'.join(lines) + '\n'
    path = os.path.join(HERE, '..', 'data', name)
    if '--check' in sys.argv:
        assert open(path).read() == text, name + ' differs'
    else:
        open(path, 'w').write(text)


def rng_(k, d=3, unit=''):
    v = sc[k]
    lo, hi = v['min'], v['max']
    f = '%.' + str(d) + 'f'
    return (f % lo) + unit if abs(hi - lo) < 0.5 * 10 ** -d else '%s to %s%s' % (f % lo, f % hi, unit)


PRED = [
    ('V1$\\dagger$', 'the event has frequency between 0.93 and 0.97 in each Gaussian cell', 'V1', rng_('V1')),
    ('V2', 'no certificate is false on the event', None, 'none, on or off it'),
    ('V3', 'certified at every date in at least 0.90 of replications where the margin on the population exceeds $5^\\circ$', 'V3 high', rng_('V3 high')),
    ('', 'and in at most 0.05 where it is below $-5^\\circ$', 'V3 low', rng_('V3 low')),
    ('V4', 'five-date pair: order of the thresholds certified in at least 0.90 of replications where the margin exceeds $5^\\circ$', 'V4 high', rng_('V4 high')),
    ('', 'and in at most 0.05 where it is below $-5^\\circ$', 'V4 low', rng_('V4 low')),
    ('V5$\\dagger$', 'TRACE wrong at no more than 0.002 of dates in the cells that are fast or have $K\\ge100$', 'V5a', rng_('V5a', 4)),
    ('', 'slow, $K=10$, $T=10$: TRACE wrong at the last date in 0.003 to 0.03 of replications', 'V5b', rng_('V5b', 4)),
    ('', 'slow, $K=10$, $T=100$: in 0.05 to 0.16', 'V5c', rng_('V5c')),
    ('V6$\\dagger$', 'MATCH wrong at no more than 0.01 of dates in the same twenty cells', 'V6a', rng_('V6a', 4)),
    ('', 'slow, $K=10$: MATCH wrong at the last date in at least 0.03 ($T=10$) and 0.30 ($T=100$) of replications; outcome: excess over the bound', 'V6b', rng_('V6b')),
    ('V7$\\dagger$', 'slow, $K=10$: TRACE wrong at the last date less often than MATCH; outcome: difference of the shares', 'V7', rng_('V7')),
    ('V8', 'slow, $K=10$, $T=100$: the last window is narrower for wrong labels, area under the curve at least 0.65', 'V8', rng_('V8')),
    ('V9', 'END correct at between 0.44 and 0.54 of dates for $T=100$, $K\\ge100$', 'V9', rng_('V9')),
    ('V10', 'RANK wrong at the share of dates at which the pattern ranks second, within 0.02, $K\\ge100$; outcome: deviation', 'V10', rng_('V10')),
    ('V11', 'the mean of $\\max_j\\eps^{\\ast}_j$ falls as $K$ grows; outcome: least fall between successive $K$, degrees', 'V11a', rng_('V11a', 1)),
    ('', 'and at $K=1000$ is below $12^\\circ$ (fast) and $15^\\circ$ (slow); outcome: value minus the bound, degrees', 'V11b', rng_('V11b', 1)),
    ('W1$\\dagger$', 'each of the five summaries has an area under the curve between 0.47 and 0.53', 'W1', rng_('W1')),
    ('W2$\\dagger$', 'the oracle classifier is right in 0.70 to 0.82 of replications', 'W2a', rng_('W2a')),
    ('', 'and at $K=1000$ within 0.05 of its value at $K=10$; outcome: difference', 'W2b', rng_('W2b')),
    ('W3', 'the order of the sample thresholds is the population order in at least 0.95 ($K=10$) and 0.999 ($K\\ge100$) of replications; outcome: excess over the bound', 'W3', rng_('W3')),
    ('C1$\\dagger$', 'Student arm: the event has frequency at most 0.80', 'C1', rng_('C1')),
]
assert sorted(k for _, _, k, _ in PRED if k) == sorted(k for k in rules if k != 'V2')
wr('experiment_predictions.tex', ['%s & %s & %s & %s\\\\' % (a, b, ('40' if k is None else str(sc[k]['n'])), o) for a, b, k, o in PRED])
informed = [k for a, b, k, o in PRED if k and (a.endswith('dagger$') or (a == '' and False))]
ninf = 0
last = ''
for a, b, k, o in PRED:
    last = a or last
    if last.endswith('dagger$'):
        ninf += 1
assert ninf == 11
rawnum('mcRulesInformed', 'Eleven', 'experiment: scored rules informed by the first version (seven of the fifteen predictions)')

ALLP1 = P1 + T5
lab, cert = [], []
for c in ALLP1:
    d, n = c['n_dates'], c['n_rep']
    head = '%s%s & %d & %d & %s' % (c['arm'], ', Student' if c['law'] == 't5' else '', c['p'], c['T'], thou(c['m']))
    lab.append(head + ' & ' + ' & '.join('%s (%s)' % (sh(c[q]['wrong'], d), sh(c[q]['last_wrong'], n)) for q in ('RANK', 'END', 'MATCH', 'TRACE')) + '\\\\')
    t = c['TRACER']
    win = '--' if t['last_certified'] == 0 else '$[%.1f,\\,%.1f)$' % (t['sum_last_window_low'] / t['last_certified'], t['sum_last_window_high'] / t['last_certified'])
    mg = '' if c['law'] == 't5' else '%.1f' % MG['part1']['%s_p%d_T%d_K%d' % (c['arm'], c['p'], c['T'], c['K'])]['worst_date_margin']
    cert.append(head + ' & %s & %s & %s & %s & %s\\\\' % (sh(t['event'], n), sh(t['certified_dates'], d), sh(t['all_dates_certified'], n), win, mg))
wr('experiment_labels.tex', lab)
wr('experiment_certificates.tex', cert)
five = []
for c in P2:
    n = c['n_rep']
    five.append('%s & %d & %s & %.2f & $[%.1f,\\,%.1f]$ & %.2f & %.2f & %s & %s & %s\\\\' % (
        c['population'].replace('_', ' '), c['p'], thou(c['m']), c['sum_B'] / n, c['sum_B_lower'] / n, c['sum_B_upper'] / n,
        c['sum_through'] / n, c['sum_bypass'] / n, sh(c['order_is_population'], n), sh(c['order_certified'], n), sh(c['event'], n)))
wr('experiment_five.tex', five)


out = ['% numbers_v9.tex -- written by replay/numbers_v9.py from the replay outputs; do not edit by hand.',
       '% \\defnum{key}{value}{status}{source}. Every number here is recomputed by a script of replay/.']
for key, s, src in rows:
    out.append('\\defnum{%s}{%s}{audited}{%s}' % (key, s, src))
text = '\n'.join(out) + '\n'
path = os.path.join(HERE, '..', 'numbers_v9.tex')
if '--check' in sys.argv:
    ok = open(path).read() == text
    print('numbers_v9.tex', 'equal' if ok else 'DIFFERS')
    sys.exit(0 if ok else 1)
open(path, 'w').write(text)
print('wrote numbers_v9.tex with %d numbers' % len(rows))
for key, s, src in rows:
    print('  %-20s %-20s %s' % (key, s, src))
