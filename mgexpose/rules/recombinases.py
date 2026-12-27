""" Recombinase rules. """

import pathlib


from ..recombinases import MgeRule
from ..utils.readers import read_mge_rules


MGE_RULES = {
    'huh_y1': MgeRule('huh_y1', 1, 0, 0, 0, 0,),
    'huh_y2': MgeRule('huh_y2', 1, 0, 0, 0, 0,),
    'relaxase': MgeRule('Relaxase', 0, 0, 1, 0, 0,),
    'rep_1': MgeRule('Rep_1', 0, 0, 1, 0, 0,),
    'rep_2': MgeRule('Rep_2', 0, 0, 1, 0, 0,),
    'gemini_al1': MgeRule('Gemini_AL1', 0, 1, 0, 0, 0,),
    'mob_pre': MgeRule('Mob_Pre', 0, 0, 1, 0, 0,),
    'moba_mobl': MgeRule('MobA_MobL', 0, 0, 1, 0, 0,),
    'rep_n': MgeRule('Rep_N', 0, 1, 0, 0, 0,),
    'trwc': MgeRule('TrwC', 0, 0, 1, 0, 0,),
    'phage_gpa': MgeRule('Phage_GPA', 0, 1, 0, 0, 0,),
    'viral_rep': MgeRule('Viral_Rep', 0, 1, 0, 0, 0,),
    'ser_tn': MgeRule('ser_tn', 1, 0, 0, 0, 0,),
    'ser_ce': MgeRule('ser_ce', 1, 0, 1, 0, 0,),
    'ser_lsr': MgeRule('ser_lsr', 0, 1, 1, 0, 0,),
    'arch1': MgeRule('Arch1', 0, 0, 0, 0, 1,),
    'arch2': MgeRule('Arch2', 0, 1, 0, 0, 0,),
    'int_bpp-1': MgeRule('Int_BPP-1', 0, 1, 0, 0, 0,),
    'int_tn916': MgeRule('Int_Tn916', 0, 1, 1, 0, 0,),
    'int_brujita': MgeRule('Int_Brujita', 0, 1, 1, 0, 0,),
    'tnpr': MgeRule('TnpR', 1, 0, 0, 0, 0,),
    'int_ctndot': MgeRule('Int_CTnDOT', 0, 0, 1, 0, 0,),
    'candidate': MgeRule('Candidate', 0, 0, 0, 0, 1,),
    'cyan': MgeRule('Cyan', 0, 0, 0, 0, 1,),
    'int_des': MgeRule('Int_Des', 0, 1, 1, 0, 0,),
    'intkx': MgeRule('IntKX', 0, 0, 1, 0, 0,),
    'integron': MgeRule('Integron', 0, 0, 0, 1, 0,),
    'myc': MgeRule('Myc', 0, 1, 0, 0, 0,),
    'int_p2': MgeRule('Int_P2', 0, 1, 1, 0, 0,),
    'rita': MgeRule('RitA', 1, 0, 0, 0, 0,),
    'ritb': MgeRule('RitB', 1, 0, 0, 0, 0,),
    'ritc': MgeRule('RitC', 1, 0, 0, 0, 0,),
    'int_sxt': MgeRule('Int_SXT', 0, 1, 1, 0, 0,),
    'tnpa': MgeRule('TnpA', 1, 0, 0, 0, 0,),
    'xer': MgeRule('Xer', 0, 0, 0, 0, 1,),
    'phage_integrase': MgeRule('Phage_integrase', 0, 1, 0, 0, 0,),
    'transposase_20': MgeRule('Transposase_20', 1, 0, 0, 0, 0,),
    'dde_tnp_isl3': MgeRule('DDE_Tnp_ISL3', 1, 0, 0, 0, 0,),
    'transposase_mut': MgeRule('Transposase_mut', 1, 0, 0, 0, 0,),
    'orfb_is605': MgeRule('OrfB_IS605', 1, 0, 0, 0, 0,),
    'dde_tnp_is240': MgeRule('DDE_Tnp_IS240', 1, 0, 0, 0, 0,),
    'dde_tnp_1_2': MgeRule('DDE_Tnp_1_2', 1, 0, 0, 0, 0,),
    'tn7_tnp_tnsa_n': MgeRule('Tn7_Tnp_TnsA_N', 1, 0, 0, 0, 0,),
    'dde_tnp_tn3': MgeRule('DDE_Tnp_Tn3', 1, 0, 0, 0, 0,),
    'dde_tnp_1_3': MgeRule('DDE_Tnp_1_3', 1, 0, 0, 0, 0,),
    'transposase_31': MgeRule('Transposase_31', 1, 0, 0, 0, 0,),
    'dde_tnp_is66': MgeRule('DDE_Tnp_IS66', 1, 0, 0, 0, 0,),
    'dde_tnp_is1595': MgeRule('DDE_Tnp_IS1595', 1, 0, 0, 0, 0,),
    'pddexk_2': MgeRule('PDDEXK_2', 1, 0, 0, 0, 0,),
    'transposase_21': MgeRule('Transposase_21', 1, 0, 0, 0, 0,),
    'dde_3': MgeRule('DDE_3', 1, 0, 0, 0, 0,),
    'dde_tnp_1': MgeRule('DDE_Tnp_1', 1, 0, 0, 0, 0,),
    'dde_tnp_4': MgeRule('DDE_Tnp_4', 1, 0, 0, 0, 0,),
    'dde_2': MgeRule('DDE_2', 0, 1, 0, 0, 0,),
    'dde_tnp_1_4': MgeRule('DDE_Tnp_1_4', 1, 0, 0, 0, 0,),
    'dde_5': MgeRule('DDE_5', 1, 0, 0, 0, 0,),
    'dde_tnp_2': MgeRule('DDE_Tnp_2', 1, 0, 0, 0, 0,),
    'dedd_tnp_is110': MgeRule('DEDD_Tnp_IS110', 1, 0, 0, 0, 0,),
    'dde_tnp_is1': MgeRule('DDE_Tnp_IS1', 1, 0, 0, 0, 0,),
    'dde_tnp_isaz013': MgeRule('DDE_Tnp_ISAZ013', 1, 0, 0, 0, 0,),
    'dde_tnp_1_5': MgeRule('DDE_Tnp_1_5', 1, 0, 0, 0, 0,),
    'dde_tnp_1_6': MgeRule('DDE_Tnp_1_6', 1, 0, 0, 0, 0,),
    'dde_1': MgeRule('DDE_1', 1, 0, 0, 0, 0,),
    'dde_tnp_1_7': MgeRule('DDE_Tnp_1_7', 1, 0, 0, 0, 0,),
    'rve': MgeRule('rve', 1, 1, 0, 0, 0,),
    'rve_2': MgeRule('rve_2', 1, 1, 0, 0, 0,),
    'rve_3': MgeRule('rve_3', 1, 1, 0, 0, 0,),
    'cas1': MgeRule('cas1', 1, 0, 0, 0, 0,),
}


def get_recombinase_rules(fn, for_recombinase_scan=False,):
    """ Obtain recombinase rules """
    if fn:
        if not pathlib.Path(fn).is_file():
            raise ValueError(f"Cannot read mge_rules from {fn}.")

        return read_mge_rules(fn, for_recombinase_scan=for_recombinase_scan,)

    mge_rules = dict(MGE_RULES)
    if not for_recombinase_scan:
        for rule in mge_rules.values():
            rule.tn3_ce_modify()

    return mge_rules
