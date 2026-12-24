
#Constant BANWORD, for use in CoMLiSI. represents segment IDs that are explicitly not lipid. So if the segment ID (or residue name if there is no segment ID) starts with
# one of these options, it is likely not a lipid, so is ignored in the running of the program.
# eg: PRO, catches PROA, PROB, etc. TIP catches TIP3 TIP4, TIP5 water models.
# ION for ion residues, same as CLA, SOD, POT
# SOL for solvent, similar to BWAT, TIP
# Protein residues

BANWORD = ("PRO", "ION", "TIP", "CLA", "SOD", "BWAT", "POT", "SOL", "ALA")


# Constant DNA_RESIDUES: contains the force-field (olpsaa/slipid/charmm) residue definitions for DNA.
# NOTE: can't do "starts with" and just use DA/DT/DG/DC, because DAPC (etc) starts with DA, and so lipid residues would be caught in this.
DNA_RESIDUES = ("DA", "DA3", "DA5", "DAN",
                "DT", "DT3", "DT5", "DTN",
                "DG", "DG3", "DG5", "DGN",
                "DC", "DC3", "DC5", "DCN") # can't do starts with: DAPC starts with DA, meaning it would be deleted. So, putting int he whole list 

# Constant RNA_RESIDUES: contans the force-field (olpsaa/charmm) residue definitions for RNA.
RNA_RESIDUES = ("RA", "RA3", "RA5", "RAN",
                "RU", "RU3", "RU5", "RUN",
                "RG", "RG3", "RG5", "RGN",
                "RC", "RC3", "RC5", "RCN")

# constant AMINO_ACID_RESIDUES: contains the force-field residue definitions for amino acids. There are a lot of these: main, N-terminal, C-terminal.
AMINO_ACID_RESIDUES = ("ALA", "NALA", "CALA",
                       "ARG", "NARG", "CARG",
                       "ARGN",
                       "ASN", "NASN", "CASN",
                       "ASP", "NASP", "CASP",
                       "ASPH", "ASH",
                       "CYS", "NCYS", "CCYS",
                       "CYS2", "CYX", "NCYX", "CCYX",
                       "GLN", "NGLN", "CGLN",
                       "QLN",
                       "GLU", "NGLU", "CGLU",
                       "GLY", "NGLY", "CGLY",
                       "GLUH", "GLH",
                       "HISD", "HID", "NHID", "CHID",
                       "HISE", "HIE", "NHIE", "CHIE",
                       "HISH", "HIP", "NHIP", "CHIP",
                       "ILE", "NILE", "CILE",
                       "LYSN", "LYN",
                       "LYS", "NLYS", "CLYS",
                       "LEU", "NLEU", "CLEU",
                       "MET", "NMET", "CMET",
                       "PHE", "NPHE", "CPHE",
                       "PRO", "NPRO", "CPRO",
                       "SER", "NSER", "CSER",
                       "THR", "NTHR", "CTHR",
                       "TRP", "NTRP", "CTRP",
                       "TYR", "NTYR", "CTYR",
                       "VAL", "NVAL", "CVAL")

#other AA residues. in ff files with amino acids.
#ASPP - protonated ASP. ALAD - Alanine Dipeptide. GLUP - protonated GLU. LSN - neutral lysine. NMA - methylamine (also NAC?)
OTHER_AA_RESIDUES = ("ACE", "AIB", "ASPP", "ALAD",
                     "CYM", "CYSH", "DAB", "GLUP",
                     "HSD", "HSE", "HSP", "HYP",
                     "LSN", "LYSH", "NAC", "NHE",
                     "NMA", "NME", "ORN", "PGLU",
                     "URE")


SOLVENT_RESIDUES = ("HOH", "HO4", "HO5", "TIP3", "TIP3P", "TP3M", "TIP4P", "TIP5P", "SPC", "WAT", "BWAT", "SOL", "DMSO") #Maybe add EtOH?

STARTWITH_RESIDUES = ("PRO", "TIP") #TIP3.... or PROA/PROB/PROC/PROD, etc


#constant sLipid common lipids. Residues taken frmo sLipid force field.

SLIPID_RESIDUES = ("CHL1", "DAPC", "DDPC", "DLPA", "DLPC", "DLPE", "DLPG", "DLPS",
                   "DMPA", "DMPC", "DMPE", "DMPG", "DMPS", "DOPA", "DOPC", "DOPE",
                   "DOPG", "DOPS", "DPPA", "DPPC", "DPPE", "DPPG", "DPPS", "DSPA",
                   "DSPC", "DSPE", "DSPG", "DSPS", "ENET", "ENTF", "ENTW", "LPPC",
                   "PDPC", "PiLPC", "POPA", "POPC", "POPE", "POPG", "POPS", "SAPC",
                   "SDPC", "SM16", "SM18", "SOPC", "TFTF")


#constant slipid fatty acid residues. I'm pretty sure these are all fatty acids. Will have to double check the connectivity to confirm. note SDS is the detergent. Maybe don't include?
SLIPID_FA_RESIDUES = ("DEC", "DHA", "DOD", "GPE", "HEP", "HXD", "HXN", "LIG",
                      "NON", "OCT", "OLEO", "PALM", "PCGL", "PEN", "PUF", "SDS",
                      "STEA", "TET", "TRI", "UND") 

# special note:   [ ENET ] ; 18:0-18:3(n-3) lipid -- Inna Ermilova
#                 [ ENTF ]; 18:0-22:5(n-6) PC -- Inna Ermilova
#                 [ ENTW ] ; 18:0-20:5(n-3) lipid - Inna Ermilova
#                 [ PDPC ]; 16:0-22:6(n-3) PC -- Inna Ermilova
#                 [ PiLPC ] ; 16:0-18:2(n-9) lipid - Inna Ermilova
#                 [ SDPC ]: 18:0-22:6(n-3) PC -- Inna Ermilova
#                 [ SAPC ] ; 18:0-20:4(n-6) lipid - Inna Ermilova
#                 [ DAPC ] ; 20:4(n-6)-20:4(n-6) PC -- Inna Ermilova
#                 [ DDPC ]; 22:6(n-3)-22:6(n-3) PC -- Inna Ermilova



ION_RESIDUES = ("BA", "BR", "CA", "CAL", "CL",
                "CLA", "CS", "F", "I", "K",
                "POT", "LI", "MG", "NA", "SOD",
                "RB", "SR", "IB", "ZN", "ION", "K+", "CL-", "IONS") #IB+ big positive ion. CES?




# List of the elements in the periodic table
PERIODIC_TABLE = ('H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne',
                  'Na', 'Mg', 'Al','Si', 'P', 'S', 'Cl', 'Ar', 'K', 'Ca',
                  'Sc', 'Ti', 'V', 'Cr', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn',
                  'Ga', 'Ge', 'As', 'Se', 'Br', 'Kr', 'Rb', 'Sr', 'Y', 'Zr',
                  'Nb', 'Mo', 'Tc', 'Ru', 'Rh', 'Pd', 'Ag', 'Cd', 'In', 'Sn',
                  'Sb', 'Te', 'I', 'Xe', 'Cs', 'Ba', 'La', 'Hf', 'Ta', 'W',
                  'Re', 'Os', 'Ir', 'Pt', 'Au', 'Hg', 'Tl', 'Pb', 'Bi', 'Po',
                  'At', 'Rn','Fr', 'Ra', 'Ac', 'Rf', 'Db', 'Sg', 'Bh', 'Hs',
                  'Mt', 'Ds', 'Rg', 'Cn', 'Nh', 'Fl', 'Mc', 'Lv', 'Ts', 'Og',
                  'Ce', 'Pr', 'Nd', 'Pm', 'Sm', 'Eu', 'Gd', 'Tb', 'Dy', 'Ho',
                  'Er', 'Tm', 'Yb', 'Lu','Th', 'Pa', 'U', 'Np', 'Pu', 'Am',
                  'Cm', 'Bk', 'Cf', 'Es', 'Fm', 'Md', 'No', 'Lr')


# In a test I did, I downloaded the LMSD and essentially looked at all of the molecular formulae in the LMSD. These are the elements I was able to see:
# Oxyben, Carbon, Hydrogen, Nitrogen, Oxygen, Phosphorus, Sulfur, Bromine, Chlorine, Fluorine, Arsenic, D (Duterium?), Iodine, Silicon, Iron. 
# I will say the Iron seemed to just be a conjugate, and not covalently bonded. So I'll ignore in this bottom list.

LIPIDMAPS_ELEMENTS = ("C", "H", "N", "O", "P", "As", "Br", "Cl", "D", "F", "I", "S", "Si")
    