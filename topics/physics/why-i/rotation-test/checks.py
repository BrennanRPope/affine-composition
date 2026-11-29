"""Checks for the rotation test (DRAFT). Run after rotation_test.py: python3 checks.py > checks_output.txt"""
import json, math, os
D = os.path.dirname(os.path.abspath(__file__)); R = json.load(open(f'{D}/results.json')); S2 = 6*math.sqrt(2); rows = []
def chk(name, ok, detail): rows.append((name, bool(ok), detail))
chk('C1 one turn reproduces complex evolution', R['R1']['evolution_error'] < 1e-12 and R['R1']['J2_plus_1'] < 1e-12, f"error {R['R1']['evolution_error']:.1e}")
chk('C2 two turns split a pair into two equal sectors', R['R2']['sector_dims'] == [2, 2] and R['R2']['agree_in_minus'] < 1e-12 and R['R2']['opposite_in_plus'] < 1e-12, str(R['R2']['sector_dims']))
chk('C3 phases add where turns agree, subtract where opposite', max(R['R3'].values()) < 1e-12, f"{max(R['R3'].values()):.0e}")
chk('C4 complex theory reaches 6 sqrt 2', abs(R['T_complex'] - S2) < 1e-9, f"{R['T_complex']:.6f}")
chk('C5 one shared turn, real numbers only, reaches 6 sqrt 2', abs(R['T_one_shared_turn'] - S2) < 1e-9, f"{R['T_one_shared_turn']:.6f}")
chk('C6 turn per system, natural strategy, under the real limit', R['T_turn_per_system_natural'] <= R['real_bound_renou'], f"{R['T_turn_per_system_natural']:.4f}")
chk('C7 turn per system, best found, under the real limit', R['T_turn_per_system_best_found'] <= R['real_bound_renou'], f"{R['T_turn_per_system_best_found']:.4f}")
chk('C8 any real local measurement, best found, under the real limit', R['T_plain_real_best_found'] <= R['real_bound_renou'], f"{R['T_plain_real_best_found']:.4f}")
chk('C9 the search can find 6 sqrt 2 when it is there (shared-turn state)', abs(max(R['R4e_seesaw_on_shared_turn']) - S2) < 1e-3, f"{max(R['R4e_seesaw_on_shared_turn']):.4f}")
chk('C10 Alice and Charlie act only on their own factors', R['R4d_locality_check'] < 1e-12, f"{R['R4d_locality_check']:.0e}")
c = R['containment']
chk('C11 turn-per-system model is a real quantum network model', max(abs(v) for k, v in c.items() if k != 'state_min_eig') < 1e-10 and c['state_min_eig'] > -1e-10, f"largest error {max(abs(v) for k, v in c.items() if k != 'state_min_eig'):.0e}")
chk('C12 no search result above the complex value', max(R['T_turn_per_system_seesaw'] + R['T_plain_real_local_seesaw']) <= S2 + 1e-9, 'ok')
for n, ok, d in rows: print(f"{'PASS' if ok else 'FAIL'}  {n}: {d}")
print(f"{sum(ok for _, ok, _ in rows)}/{len(rows)} pass")
