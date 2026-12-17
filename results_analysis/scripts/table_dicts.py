
def demo_dict(chal):
    '''
    Returns values of a dictionary that has challenge 
    as a key and the values are the parameters of the
    challenge.
    
    :param chal: Name of challenge
    '''
    demo_dict = {
                    "admixture": 
                        (
                            ["Modern_pop1_proportion_admixture", "Modern_pop1_generations_since_admixture", "Modern_pop2_proportion_admixture", "Modern_pop2_generations_since_admixture"],
                            {
                                "Modern_pop1_proportion_admixture": "$\\%\\text{admix}_1$", 
                                "Modern_pop1_generations_since_admixture": "$T\\text{admix}_1$", 
                                "Modern_pop2_proportion_admixture": "$\\%\\text{admix}_2$", 
                                "Modern_pop2_generations_since_admixture": "$T\\text{admix}_2$"
                            }
                        ),

                    "bottleneck":
                        (    
                            ["generations", "post_decline_fraction"],
                            {
                                "generations": "$T$",
                                "post_decline_fraction": "$\\nu$"
                            }
                        ),

                    "secondary_contact":
                        (
                            ["mainland_population_size", "island_population_size", "generations_since_split", "generations_since_migration", "migration_rate"],
                            {
                                "mainland_population_size": "$N_\\text{main}$",
                                "island_population_size": "$N_\\text{island}$",
                                "generations_since_split": "$T_\\text{split}$",
                                "generations_since_migration": "$T_\\text{mig}$",
                                "migration_rate": "$m$"
                            }
                        ),

                    "growth":
                        (
                            ["generations", "post_growth_scaling"],
                            {
                                "generations": "$T$",
                                "post_growth_scaling": "$\\nu$"
                            }
                        ),

                    "split_migration":
                        (
                            ["AFR_population_size", "EUR_population_size", "generations_since_split", "migration_rate"],
                            {
                                "AFR_population_size": "$N_\\text{AFR}$",
                                "EUR_population_size": "$N_\\text{EUR}$",
                                "generations_since_split": "$T_\\text{split}$",
                                "migration_rate": "$m$"
                            }
                        )

                    }
    return demo_dict[chal]

def participant_dict(uid):
    '''
    Returns the value of a dictionary that takes uid as a 
    key conneting to a formal name of the participant or the group name.
    
    :param uid: Description
    '''
    participant_dict = {
        'peterlaurin': 'Garud Lab Group',
        'alouette': 'Zhang',
        'avaughn': 'Vaughn',
        'tstentella': 'Stentella and Arndt',
        'huangdaxian': 'Xmon Group', # or Chen and Huang
        'Igelkott': 'Mackintosh',
        'srong': 'Rong',
        'austin.t.daigle': 'Daigle',
        'rgollnisch': 'Gollnisch',
        'lzong': 'Zong',
        'wang0207': 'Wang',
        'solomonsloat': 'Sloat',
        'JiatongLiang': 'Liang'
    }
    return participant_dict[uid]

def method_dict(uid):
    '''
    Returns the value of a dictionary that takes uid as a 
    key connecting to the method used.
    
    :param uid: Description
    '''
    method_dict = {
        'Igelkott': {'sweep': '', 'demographic': 'moments w/ windowed SFS'}, # Might wan to flesh out specifics
        'srong': {'sweep': 'composite of multiple summary statistics. 51 SNP windows with a step size of 10 SNPs', 'demographic': 'Relate (Spiedel et al. 2019) and gLike (Fan et al, 2025)'},
        'huangdaxian': {'sweep': "Tajima's D from scikit-allel and haplotype-based methods from the selscan. Various window sizes.", 'demographic': ''},
        'tstentella': {'sweep': '', 'demographic': 'HetDister.jl'},
        'avaughn': {'sweep': 'Derived allele frequency', 'demographic': 'mushi and metagaming'},
        'alouette': {'sweep': 'moments to calculate Dz statistic', 'demographic': ''},
        'peterlaurin': {'sweep': 'H12', 'sweep_bgs': 'H12 and Domain Adaptation Neural Network', 'demographic': ''},
        'rgollnisch': {'sweep': 'RAiSD (Alachiotis and Pavlidis 2018)', 'demographic': 'Stairway Plot 2 (Liu and Fu 2020)'},

        'austin.t.daigle': {'sweep': '', 'demographic': ''},
        'lzong': {'sweep': '', 'demographic': ''},
        'wang0207': {'sweep': '', 'demographic': ''},
        'solomonsloat': {'sweep': '', 'demographic': ''},
        'JiatongLiang': {'sweep': '', 'demographic': ''},
    }
    return method_dict[uid]

def method_detailed_dict(uid):
    '''
    Returns the value of a dictionary that takes uid as a 
    key connecting to the method used.
    
    :param uid: Description
    '''
    method_dict = {
        'Igelkott': {'sweep': '', 'demographic': 'moments w/ windowed SFS'}, # Might wan to flesh out specifics
        'srong': {'sweep': 'composite of multiple summary statistics. 51 SNP windows with a step size of 10 SNPs', 'demographic': 'Relate (Spiedel et al. 2019) and gLike (Fan et al, 2025)'},
        'huangdaxian': {'sweep': "Tajima's D from scikit-allel and haplotype-based methods from the selscan. Various window sizes.", 'demographic': ''},
        'tstentella': {'sweep': '', 'demographic': 'HetDister.jl'},
        'avaughn': {'sweep': 'Derived allele frequency', 'demographic': 'mushi and metagaming'},
        'alouette': {'sweep': 'moments to calculate Dz statistic', 'demographic': ''},
        'peterlaurin': {'sweep': 'H12', 'sweep_bgs': 'H12 and Domain Adaptation Neural Network', 'demographic': ''},
        'rgollnisch': {'sweep': 'RAiSD (Alachiotis and Pavlidis 2018)', 'demographic': 'Stairway Plot 2 (Liu and Fu 2020)'},

        'austin.t.daigle': {'sweep': '', 'demographic': ''},
        'lzong': {'sweep': '', 'demographic': ''},
        'wang0207': {'sweep': '', 'demographic': ''},
        'solomonsloat': {'sweep': '', 'demographic': ''},
        'JiatongLiang': {'sweep': '', 'demographic': ''},
    }
    return method_dict[uid]

def table_entry(chal, uid):
    '''
    Returns the competitor name and approach for a challenge's results table,
    as written in the paper's tables (GHISTPaper2025/main.tex). Some uids are
    named differently between challenges (e.g. austin.t.daigle). Submissions
    with no row in the paper fall back to participant_dict and method_dict.

    :param chal: Name of challenge
    :param uid: Synapse user name of the submitter
    '''
    dsj = r"Daigle, Sloat, \& Johri"
    composite = "composite of multiple summary statistics"
    supervised = r"Supervised ML \& manual inspection"
    table_entry_dict = {
        "bottleneck": {
            "austin.t.daigle": ("Daigle", "dadi w/ time correction"),
            "tstentella": (r"Stentella \& Arndt", "IBSpector.jl"),
            "avaughn": ("Vaughn", "mushi"),
            "wang0207": ("Wang", "No write-up"),
            "rgollnisch": ("Gollnisch", r"Stairway Plot 2 \& GADMA + dadi"),
            "solomonsloat": (dsj, "fastsimcoal2"),
            "srong": ("Rong", "Relate and gLike"),
            "JiatongLiang": ("Liang", "No write-up"),
        },
        "secondary_contact": {
            "srong": ("Rong", "Relate w/ visual estimation"),
            "solomonsloat": (dsj, "fastsimcoal2"),
            "avaughn": ("Vaughn", "Simulation-based joint SFS fitting"),
        },
        "growth": {
            "Igelkott": ("Mackintosh", "moments w/ windowed SFS"),
            "austin.t.daigle": (dsj, "dadi"),
            "tstentella": (r"Stentella \& Arndt", "IBSpector.jl"),
            "srong": ("Rong", "Relate and gLike"),
        },
        "split_migration": {
            "srong": ("Rong", "Relate and gLike"),
            "austin.t.daigle": (dsj, "dadi"),
        },
        "single_sweep": {
            "rgollnisch": ("Gollnisch", "RAiSD"),
            "alouette": ("Zhang", "moments to calculate Dz statistic"),
            "austin.t.daigle": ("Daigle", supervised),
            "peterlaurin": ("Laurin", "H12"),
            "avaughn": ("Vaughn", r"Derived allele frequency \& metagaming"),
            "srong": ("Rong", composite),
            "lzong": ("Zong", ""),
            "wang0207": ("Wang", ""),
            "huangdaxian": ("Chen and Huang", "Tajima's D"),
        },
        "single_sweep_bgs": {
            "austin.t.daigle": ("Daigle", supervised),
            "avaughn": ("Vaughn", r"Derived allele frequency \& metagaming"),
            "srong": ("Rong", composite),
            "alouette": ("Zhang", "moments to calculate Dz statistic"),
            "huangdaxian": ("Chen and Huang", "nSL"),
            "rgollnisch": ("Gollnisch", "RAiSD"),
            "peterlaurin": ("Laurin", "H12 and Domain Adaptation Neural Network"),
        },
        "multi_sweep": {
            "srong": ("Rong", composite),
            "huangdaxian": ("Chen and Huang", "Tajima's D"),
            "avaughn": ("Vaughn", "Derived allele frequency"),
            "rgollnisch": ("Gollnisch", "RAiSD"),
            "alouette": ("Zhang", "moments to calculate Dz statistic"),
            "austin.t.daigle": ("Daigle", supervised),
            "peterlaurin": ("Laurin", "H12"),
            "lzong": ("Zong", ""),
        },
        "multi_sweep_bgs": {
            "srong": ("Rong", composite),
            "rgollnisch": ("Gollnisch", "RAiSD"),
            "alouette": ("Zhang", "moments to calculate Dz statistic"),
            "avaughn": ("Vaughn", "Derived allele frequency"),
            "austin.t.daigle": ("Daigle", supervised),
            "huangdaxian": ("Chen and Huang", "Tajima's D"),
            "peterlaurin": ("Laurin", "H12 and Domain Adaptation Neural Network"),
        },
    }
    try:
        return table_entry_dict[chal][uid]
    except KeyError:
        method = 'sweep' if 'sweep' in chal else 'demographic'
        return participant_dict(uid), method_dict(uid)[method]

def table_caption(chal):
    '''
    Returns the caption and label for a challenge's results table, as in the
    paper (GHISTPaper2025/main.tex). Returns None for a challenge the paper
    has no table for (admixture).

    :param chal: Name of challenge
    '''
    table_caption_dict = {
        "bottleneck": ("Top submissions for the Bottleneck challenge.", "tab:2025_Chal1"),
        "secondary_contact": ("Top submissions for Secondary Contact challenge.", "tab:2025_Chal2"),
        "growth": ("Top submissions for the Growth with background selection challenge.", "tab:Chal3"),
        "split_migration": ("Top submissions for the Split Migration with background selection challenge.", "tab:Chal4"),
        "single_sweep": ("Top submissions for the Single Sweep challenge.", "tab:Chal6"),
        "single_sweep_bgs": ("Top submissions for the Single Sweep with background selection challenge.", "tab:Chal7"),
        "multi_sweep": ("Top submissions for the Multiple Sweep challenge.", "tab:Chal8"),
        "multi_sweep_bgs": ("Top submissions for the Multiple Sweep with background selection challenge.", "tab:Chal9"),
    }
    return table_caption_dict.get(chal)
