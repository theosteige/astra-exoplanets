"""Additional triage set after nine exploratory mock pairs and before independent mocks or survey use."""
def gate(d):
    return bool(d['pass_every'] and d['combined']>=6. and d['protected_z']>=7.1
        and d['shape_z']>=6. and d['shape_visit']>=2. and d['shape_wing']>=2.5
        and d['protected_drop']>=4. and d['protected_drop2']>=1.6
        and d['secondary_z']<3.5 and d['odd_max']<3. and d['near_power']<.10
        and d['residue_max']<3.5 and d['R']<=2.5)
