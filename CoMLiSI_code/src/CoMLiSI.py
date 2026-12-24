#!/usr/bin/env python
# coding: utf-8

# In[2]:

"""
initial program/classes were shamefully borrowed from the charmm-gui tutorials on PDB files. They have been updated to suit my needs.


https://www.charmm-gui.org/?doc=lecture&module=scientific&lesson=7

in short, showing how to read in and parse PDB files. This is for the double bond
checker. Short steps - read in the file. Ideally parse out the lipids.



Going to try to move some things around.
Specifically, new class - Lipid/Sequence. This is basically a list of atoms.
PDB reads and parses the file. It then makes a dictionary: residue and list of atoms.
It'll then turn the list of atoms into individual lipids.
The lipids should then replace the list of atoms. 


2024-07-30:
Update: After staring at spreadsheets and structures for a long time, I'm making this version 2.
The basic plan is that I want to adjust the numbers in bond calculations. 

TODO:
1. update bond calculation numbers from the CHARMM-GUI 410 membrane
2. increase/update readability of the code - split the classes into their own files, refactor code so looping less/etc
3. shiny GUI - python? r?


2026-04-14:
Update: trimming the fat on this one - bunch of unused methods and such.


"""


import copy
import csv
import math
import re
import sys
import zipfile
from datetime import date
import time
import statistics
import pathlib
import MDAnalysis as mda
import tempfile
import logging
import constants2
import utility
#import Point

from utility import verbose_print
from Point import Point

logger = logging.getLogger(__name__)
logging.basicConfig(format="%(levelname)s | %(asctime)s | in %(funcName)s | %(message)s", level = logging.INFO)

class Atom:
    """
    A class to represent an individual Atom, as read in by a line in a PDB file.
    
    Attributes
    line - the line from the PDB file representing an atom. Defined by the PDB file format, ATOM or HETATM field. See: https://www.biostat.jhsph.edu/~iruczins/teaching/260.655/links/pdbformat.pdf for details.
    
    serial      - atom serial number. If serial number is greater than 99999, set to -1.
    name        - atom name. Often Element and atom indicator, eg "C25" or "H5R"
    altLoc      - alternative location indicator
    resName     - residue name, eg POPC (POP...)
    chainID     - chain identifier
    resSeq      - residue sequence number
    iCode       - code for insertions of residues
    x           - X coordinate (Angstroms)
    y           - Y coordinate (Angstroms)
    z           - Z coordinate (Angstroms)
    occupancy   - Occupancy (important for flexible structures)
    tempFactor  - Temperature factor
    segmentID   - segement identifier, eg "MEMB", "PROA", "TIP3", etc
    element     - atom element symbol
    charge      - atom charge
    bonds       - list of Bond objects, representing bonds between this atom and every other atom within a Lipid object
    cleanBonds  - list of Bond objects representing bonds calculated to be true, based on distance between the atoms
    numBonds    - number of bonds atom has
    sortedBonds     - bonds list (from above), however sorted in ascending order
    nearestBonds    - X number of nearest neighbour bonds from the sorted bonds list


    Methods
    __init__            - initializes the Atom class, parses the line from the PDB file, assigns standard values for missing variables
    __getitem__         - returns the Atom object as the value of a dictionary, with a specified key.
    __repr__            - returns a printable string representation of the Atom object.
    __str__             - returns a human readable string representation of the Atom object.
    checkElement        - extracts element symbol from atom name
    cleanBondList       - populates and returns cleanBonds. Saves bond pairs calculated to be true bonds based on distances between atoms.
    makeSegment         - populates the segment ID with "LIPID"
    printLine           - returns/prints the atom information into a format to be saved as a pdb file
    sortBonds           - sorts the bonds list by distance (ascending order), saves the list, and returns it
    assignNeighbours    - assignes X nearest neighbour bonds from the sorted bond list to a new list

    """

    def __init__(self, line, lineCount, v):                  # these are from the PDB file specifications
        self.line = line
        try:
            self.serial = int(line[6:11])          # atom serial number
        except ValueError:
            verbose_print("Non valid serial number detected. Assigning serial -1", v = v) #should be print
            verbose_print(line[6:11], v = v) #should be print
            self.serial = -1
            
        self.atom = line[0:6].strip()          # potentially "ATOM" or "HETATM"
        self.name = line[11:16].strip()        # Atom name
        self.altLoc = line[16:17].strip()      # Alternative location indicator
        self.resName = line[17:21].strip()     # Residue name - note, increased to 17:21,
                                               # because some characters were being lost
        self.chainID = line[21:22]             # Chain identifier
        self.resSeq = int(line[22:26])         # residue sequence number
        self.iCode = line[26:27].strip()       # code for insertions of residues
        self.x = float(line[30:38])            # X coordinate (angstroms)
        self.y = float(line[38:46])            # Y coordinate (angstroms)
        self.z = float(line[46:54])            # Z coordinate (angstroms)
        self.occupancy = line[54:60].strip()   # Occupancy (impt for flexible structures)
        self.tempFactor = line[60:66].strip()  # Temperature factor
        self.segmentID = line[72:76].strip()   # Segment identifier - should be
                                               # MEMB/PROA/etc
        self.element = line[76:78].strip()     # Element Symbol
        self.charge = line[78:80].strip()      # Charge
        if self.occupancy: self.occupancy = float(self.occupancy)
        if self.tempFactor: self.tempFactor = float(self.tempFactor)
        if not self.segmentID: self.makeSegment()
        if len(self.segmentID) < 2: self.makeSegment()
        if len(self.name) == 1: self.nameCheck()
        
        self.lineCount = lineCount
        self.verbose = v
        self.bonds = []
        self.sortedBonds = []
        self.nearestBonds = []
        self.cleanBonds = []
        self.numBonds = 0
        self.altName = ""
        self.totalBondOrder = 0.0
        self.oldName = ""
        self.atomErrors = []
        self.checkElement_update()


    def __getitem__(self, key):
        return self.__dict__[key]


    def __repr__(self):
        return f"<Atom {self.name}.{self.serial} in {self.resName}{self.resSeq}, {self.segmentID}>"


    def __str__(self):
        return f"Atom: {self.name}.{self.serial}, coordinates[{self.x},{self.y},{self.z}], in {self.resName}{self.resSeq} {self.segmentID}"


    def checkElement_update(self):
        """
        Idea for this function is to check the element.
        
        If the element is null, generate it from the atom name. Remove digits, and compare that to the list of elements found in lipidmaps. If not in this list, and 2 letters (should be like HA or HD or something), check the first character. If that is not in the list from LipidMaps, then its an unknown element. Throw warning/error, and set it to be a neutral element or something similar.

        Attempted logic:
        1. if element is null, make the element from the name
        2. Check if the element has less than 1 or more than 2 digits. Error here if true
        2.1 NOTE: check atomtypes for all the force fields. SLIPIDS has some definitions that are 3, but are things like "CES" or "POT". So maybe check the names against the ions list?
        2.2 this will have to be later because I'm being too strict here
        3. is the element in the lipidmaps approved list? if yes, return. IF no:
        4. if the element has length 2, is the first digit in the list (so is it CR, HA, HB, etc)? if yes, then it's good.
        5. failing all of that: unrecognized lipid error. set to XX (or something), define XX later on, make error.
        
        If element isn't null, compare it to the list. if it's not in the list, ...
            1. check if it and the atom name (with the same as above) are the same and both not in the list. If not, unknown element
            2. if atom name is different than element... element might be something "wrong" ;like 2. so go with the atom name if it fits.

        UPDATE: when doing this, the problem when the element is assigned to something incorrect, like a number, occurred instantly. EG: 0C31 had in the element section "0" as the element. Therefore, it passed the first "if not self.element" test, so never went to makeElementFromName. So perhaps, do a regex and delete numbers?
        """

        if not self.element: #empty string, or None
            logger.warning(f"{self.name}: not self.element, making element from name")
            self.makeElementFromName()
        elif not type(self.element) is str: #if it's not a string, so int, other thing it shouldn't be
            logger.warning(f"{self.name}: self.element is not a string, making element from name")
            self.makeElementFromName()
        elif any(char.isdigit() for char in self.element): #if the element has a number but as a string. That shouldn't be
            logger.warning(f"{self.name}: {self.element} contains one or more digits, making element from name")
            self.makeElementFromName()

        # 2025-10-07 UPDATE
        # going to modify this slightly. So initially went from "if it's 0 or 3+ then throw an error. Going to modify this so that if it's 0, then error.
        # In the case of HNF (being hydrogen on a nitrogen group, as example), this was throwing an error which caused a lot of issues overall. So, change this.
        # Is it in the lipidmaps elements? If no: are the first 2 letters? no? first letter? no? then element not found error.

        if len(self.element) < 1: #if the element has 0 or fewer digits... error
            atmError = (self.element, self.name, self.serial, 0, "Unrecognized element: No element or name detected. Please check file, element set to XX")
            self.atomErrors.append(atmError)
            self.element = "XX"
            return

        if self.element in constants2.LIPIDMAPS_ELEMENTS: #if the element as is is in the list of approved elements, return. all good.
            # print(f"{self.element} is in the lipidMaps element list!")
            return

        if self.element[:2] in constants2.LIPIDMAPS_ELEMENTS:
            #so if the first 2 digits are in the element list, then it's an element
            print(f"atom {self.name} with element: {self.element}")
            print(f"{self.element}'s first 2 digits {self.element[:2]} are in the lipidMaps element list. Setting element to {self.element[:2]}.")
            self.element = self.element[:2]
            return

        if self.element[:1] in constants2.LIPIDMAPS_ELEMENTS:
            #in this case the first digit is in the element list, then it's an element.
            print(f"atom {self.name} with element: {self.element}")
            print(f"{self.element}'s first digit {self.element[:1]} is in the lipidMaps element list. Setting element to {self.element[:1]}.")
            self.element = self.element[:1]
            return

        atmError = (self.element, self.name, self.serial, 0, f"Unrecognized element: '{self.element}'. Please check file. Element set to Placeholder")
        self.atomErrors.append(atmError)
        self.element = "XX"
        return


    def makeElementFromName(self):
        """
        super basic, element name is empty (confirm this), take the name of the atom, remove non letter characters, set that as the element.
        """
        
        try:
            trimName = re.sub(r'[^A-Z|^a-z]*', '', self.name) #regular expression. Remove not A-Z or a-z as many times as necessary in self.name 
            self.element = trimName
        except:
            logging.error("try trim name didn't work. Setting element name to XX")
            self.element = "XX"
        logger.warning(f"{self.name} element updated to: {self.element}")


    def nameCheck(self):
        """
        This is in response to a weird bug I found. In short, in the PDB file, if the atom names are the same (i.e., just the element name), and there's an error, this gets propagated throughout the chain, and everything comes up as an error, which isn't true. So to deal with that, I'm going to set the name that's read in as the old name, and the new name will be the name and the serial number.
        """

        if len(self.name) != 1:
            #print("ERROR") #note to get to this spot self.name needs to be 1, so this shouldn't trigger
            return

        self.oldName = self.name

        tempName = self.name + str(self.serial)
        if len(tempName) > 4:
            tempName = self.name+str(self.serial)[-3:]

        self.name = tempName

        return


    def printLine(self):
        """return a string representation of a line to print/save the atom to a file
        
        So there is a bit of an issue. In PDB files where the atom name is not unique, I can't then pick an individual atom to represent differently. Thus, I need to ensure
        that the atom names are unique. So, modifying this such that if the atom name is just an element (i.e., 1 character), add the serial to it, thus making it a unique element.
        Assuming the initial PDB file is not too large when reading in. We'll cross that bridge when the time comes.
        
        ATOM
        HETATM Format ( A6,I5,1X,A4,A1,A3,1X,A1,I4,A1,3X,3F8.3,2F6.2,6X,A4,A2,A2 ) 
    
        https://help.perforce.com/pv-wave/12.0/PVWAVE_Online_Help/pvwave.html#page/Foundation%2Fap.a.format.066.09.html%23ww423073

        UPDATE: 2024-11-05 due to some things happening, specifically in the PDB files afterwards, we see that "resName" goes from 4 to 3 (so POPC -> POP), change the resName
            go from 'strFormat2 += f"{self.resName[:3]:>3}" ' to .resName[:4]:<4}

        """

        if len(self.oldName) > 1: #if the oldname exists...
            newName = self.oldName
        else:
            newName = self.name
    
        strFormat2 = ""
        strFormat2 += f"{self.atom:6}"
        strFormat2 += f"{self.serial:>5}"
        strFormat2 += f"{'':1}"
        strFormat2 += f"{newName:<4}"
        strFormat2 += f"{self.altLoc:1}"
        strFormat2 += f"{self.resName[:4]:<4}" #resname 4 so that POPC stays POPC and not POP. also, <4 makes it POP_ and not _POP 
        strFormat2 += f"{self.chainID:1}"
        strFormat2 += f"{self.resSeq:>4}"
        strFormat2 += f"{self.iCode:1}"
        strFormat2 += f"{'':3}"
        strFormat2 += f"{self.x:>8.3f}"
        strFormat2 += f"{self.y:>8.3f}"
        strFormat2 += f"{self.z:>8.3f}"
        strFormat2 += f"{self.occupancy:>6.2f}"
        strFormat2 += f"{self.tempFactor:>6.2f}"
        strFormat2 += f"{'':6}"
        strFormat2 += f"{self.segmentID[:4]:4}"
        strFormat2 += f"{self.element:>2}"
        strFormat2 += f"{self.charge:2}\n"

        return strFormat2


    def cleanBondList(self):
        """Removes bond pairs calculated "not bonded" from the bond list, and returns the list. 
        
        Note for development:
        cleanBonds should begin as a blank list. Method takes this blank list, and for each bonds element (a bond object), checks if it is calculated to be bonded. If bonded, copies this bond over to cleanBonds from bonds.
        Returns the cleanBonds list
        
        Previously, was going to do a deep copy then delete elements, however due to the looping not restarting from previous iterations, this ended up skipping elements every time. Thus, the append worked better and faster.
        
                     
        NOTE:
        Logic has changed. So initially tried to do a deep copy of the list of bonds, go through and delete the ones that failed the bond test.
        But that was causing issues - namely, I would start at the first element, remove it, and then when the loop would return, the second element had
        already become the first element, and thus would get skipped.
        I.e., list: 0,1,2,3. first element (0) is removed. 1 becomes first element. loop ends. code looks at second element (now 2). 1 is skipped, 
        because it is the first element which was already looked up.
        So, to avoid this, just reversed it. Instead of deleting elements, I have a blank list and I append to it the bonds that do pass.
        """
        
        #Try instead of deleting from a copy, just make a new list
        for i in self.cleanBonds:
            verbose_print("clean bonds should be empty", v = self.verbose) #another oneof those "shouldn't get here"
            verbose_print(i.name, v = self.verbose)
        
        for i in self.bonds:
            if i.bonded:
                self.cleanBonds.append(i)
            elif not i.bonded:
                pass #I feel like more should be here, but I'm not sure what to put.
            else:
                verbose_print("you have befallen a terrible fate", v = self.verbose) #should never reach this
        
        self.numBonds = len(self.cleanBonds)
        self.assignBondOrder()
        
        return self.cleanBonds


    def assignBondOrder(self):
        """assigns the bond order parameter
        
        Add up all of the bond order numbers for each of the bonds attached to the atom. Save that value.
        """

        if self.numBonds == 0:
            logging.warning(f">>Atom {self.name} had no bonds detected")
            verbose_print("no bonds detected", v = self.verbose) #shouldn't be here
            return
        
        for b in self.cleanBonds: #if no bonds, this willb e empty. But we know there are bonds because of the above check
            self.totalBondOrder += b.getBondOrder()


    def makeSegment(self):
        """Assignes atom to the segment LIPID
        
        In short: if there is no segment ID, this function will make it.
        
        
        """
        #so to get here, the segment id has to be null.

        #UPDATE: 2025-01-14: found in a situation that there were no segment IDs at all, and there were water residues in there.
        #        So, checking if the residue name is one of the banned words, send that as the segmentID so it gets caught.

        #banWord = ("PRO", "ION", "TIP", "CLA", "SOD", "BWAT", "POT", "SOL") #so these are the segment ids that we don't want. like, PRO refers to PROA PROB, and maybe PROC/D.
                                                                            #CLA is supposed to be calcium ion, SOD, sodium ion, POT for potassium, BWAT, TIP, are water models.
                                                                            #SOL refers to solvent.

        # 18-6-2025: Need to add to banword. For example, 

        if any(self.resName.upper() in l for l in [constants2.DNA_RESIDUES, constants2.RNA_RESIDUES,
                                           constants2.AMINO_ACID_RESIDUES, constants2.OTHER_AA_RESIDUES,
                                           constants2.SOLVENT_RESIDUES, constants2.ION_RESIDUES]):

            self.segmentID = self.resName
        elif self.resName.startswith(constants2.STARTWITH_RESIDUES):
            self.segmentID = self.resName
        else:
            self.segmentID = "LIPID"


    def sortBonds(self):
        """Sort the total bond list by the bond distances for neighbour calculations"""
                
        self.sortedBonds = sorted(self.bonds, key=lambda Bond: Bond.distAB)

        return self.sortedBonds


    def assignNeighbours(self):
        """
        Assign the nearest neighbours to a list of bonds.
        
        Stores one more than the expected number of neighbours
        """
        
        if self.sortedBonds == []:
#            print("sortedBonds is []. Running sortBonds()")
            self.sortBonds()
        
        index = 0
        
        if self.element == 'C': #carbon, look for closest 5 neighbours
            index = 6

        elif self.element == 'H': #hydrogen, look for closest 2 neighbours
            index = 3

        elif self.element == 'N': #nitrogen look for closest 4 neighbours
            index = 6

        elif self.element == 'O': #oxygen look for closest 3 neighbours
            index = 4

        elif self.element == 'P': #phosphorus look for closest 6 neighbours
            index = 6                        

        else:
            verbose_print(f"Error. Element {self.element} is not recognized.", v = self.verbose)
            return
        
        if index > len(self.sortedBonds):
            index = len(self.sortedBonds)
        
        for i in range(index):
            self.nearestBonds.append(self.sortedBonds[i])
            verbose_print(f"{self.sortedBonds[i]} with distance {self.sortedBonds[i].distAB}. Predicted: {self.sortedBonds[i].bondType}", v = self.verbose)
        verbose_print(f"for the rest of the bonds in distance order, please call '<Atom>.showSortBonds()'", v = self.verbose)


    def makeAltName(self, code):
        self.altName = self.element + str(code)  



class Lipid:
    """
    A class to represent a Lipid, which is a collection of Atoms.
    
    Attributes
    
    lipidID - "name" of the lipid. Standard is the key representing the lipid from sequence dictionary. eg: POPC
    atoms - list of Atom objects
    transBonds - list of tuples - bond position and if trans(true)/cis(false)
    isCCBond - boolean. is there at least one C=C bond in the lipid?
    tBondList - list of C=C bonds that are trans
    cBondList - list of C=C bonds that are in cis
    resBondList - list of bonds with potential resonance character <- Update 2024/12/02
    adjMatrix - 2D list of the adjacency matrix, with every atom in the Lipid
    trimAdjMatrix - 2D list of the trimmed adjacency matrix after elementAdjMatrixRemove/Save.
    bondErrorList - list: a list of tuples containing details about the errors detected in the structure. tuple: (Element, atom name, atom serial number, number of bonds, error code -too many bonds/not bonded, etc)
    structureError - boolean:
    bondMatrix - 2D list. full bond matrix. every atom bonded to every other atom.
    bondMatrixHeader - 2D list. full bond matrix, with added first column/row with the Atom element+serial number.
    bondMatrixPos - 2D list. full bond matrix of bondPos, including Atom element+serial number first column/row
    bondMatrixDist - 2D list, matrix of bond distances between each Atomand every other Atom.  including atom element+serial number first column/row
    adjCCMatrix - 2D list. adjacency matrix, but contains if the C=C bond is CIS or TRANS
    
    
    Methods
    __init__ - initializes the lipid class, runs genBonds(), genAdjMatrixAlt(), findCCBonds() and getTransBonds()
    genBonds() - generates the full bond matrix 
    assignBonds() - assigns the list of bonds to each atom. i.e., assigns the row associated with an atom, to that atom, that was generated in genBonds
    cleanBond() - removes unlikely bonds from each Atom in the Lipid, by calling Atom.cleanBondList() on each of them
    bondCheck() - first of error checking methods: checks each atom is bonded to enough other Atoms to be reasonable.
    getBondMatrix() - generates bondMatrixHeader, prints bond matrix, and bond distance matrix (ish)
    printBondMatrix() - prints bond matrix (specified bond matrix or self.bondMatrix) showing "bondPos" to screen, or can take an input to print the distance metric distAB instead of the name
    getBondErrors() - returns the bondErrorList - TODO COMPLETE THIS
    genAdjMatrixAlt() - generates an adjacency matrix based on the cleaned bond list 
    elementAdjMatrixRemove() - makes a smaller adjacency matrix, with one element removed from the original
    elementAdjMatrixSave() - makes a smaller adjacency matrix, containing only the element specified
    genCCAdjMatrix() - generates adjacency matrix with carbon-carbon cis/trans bonds. Will take in an adjacency matrix, or use default full adj matrix - adj matrix, if cis/trans bond, change label to cis/trans
    printAdjMatrixTestVersionTwo() - improved method for printing the adjacency matrices. Will print a specified matrix, or the default full adjMatrix
    findCCBonds() - for each C=C bonds, determine if they're cis/trans using bondConfig, return
    checkCCBond() - further error checking for C=C double bonds
    bondConfig() - using distance of hydrogens, predicts if the C=C bond is cis or trans
    getTransBonds() - after findCCBonds is run, prints a list of which atoms have a cis or trans bond
    get_atoms() - returns a list of all the atoms
    printPDF() - TODO write function. Print a report of the lipid, as well as any errors found within the structure, to a pdf.
    writeAdjMatrix() - accpets an adjacency matrix, writes the matrix to a csv file. If no matrix supplied, defaults to full adjMatrix.
    writeTrimAdjMatrix() - writes the trimmed matrix to a csv file. Matrix trimmed by the elementAdjMatrixRemove/save methods.
    writeCCAdjMatrix() - writes the carbon-carbon adjacency matrix to a file.
    genDistBondMatrix() - generates matrix of bond distances including element header, for printing or writing to file.
    genPosBondMatrix() - generates a matrix of bonds with the bondPos ([X-Y] pairs), for printing to screen or writing to file purposes
    writeBondMatrixV2() - takes in a bond matrix (default matrix with header), and writes to a specified csv file.
    writeBondMatrix() - writes the bondmatrix header to a specified csv file (deprecated?)
    writePosBondMatrix() - writes the generated position bond matrix to a specified csv file.
    writeDistBondMatrix() - writes the generated distance bond matrix to a specified csv file.
    writeDistBondMatrix_OLD() - deprecated. generates a distance bond matrix, then writes to file. replaced by other methods
    printBondMatrixVersionTwo() - takes a bond matrix, prints to screen. defaults to bond matrix with header
    printBondMatrix() - deprecated. takes a bond matrix and if displaying bondPos or distAB. prints to screen.
    readAdjMatrix() - TODO write: read in an adjacency matrix for comparing structure purposes
    
    Method order flow (for chained methods)
    genBonds -> assignBonds -> cleanBonds -> bondCheck
    
    findCCBonds -> calls: bondConfig
    
    getTransBonds (requires findCCBonds)
    
    genCCAdjMatrix (requires: getTransBonds, adjacency matrix (genAdjMatrixAlt), 
    
    printAdjMatrixTestVersionTwo (requires an adj matrix to have been made, so genAdjMatrixAlt)
    
    elementAdjMatrixRemove/elementAdjMatrixSave - requires an adj matrix
    

    Independent methods
    __str__, __repr__ - string representations of the Lipid class.
    
    """

    def __init__(self, lipidID, atoms, v): #other things here
        self.lipidID = lipidID
        self.atoms = atoms #list of atoms read in from the PDB parser
        self.verbose = v
        self.transBonds = []
        self.isCCBond = None
        self.tBondList = []
        self.cBondList = []
        self.resBondList = []
        self.adjMatrix = []
        self.trimAdjMatrix = []
        self.bondErrorList = []
        self.structureError = False
        self.bondMatrix = []
        self.bondMatrixHeader = []
        self.bondMatrixPos = []
        self.bondMatrixDist = []
        self.bondMatrixBondedPos = []
        self.adjCCMatrix = []
        self.CCList = [] 
        self.centerXYZ = []
        self.middleXYZ = []
        self.medianXYZ = []
        self.cleanBondLipidList = []
        self.bondDictionary = {}
        self.bondStatDictionary = {} # this is for the histogram to send to R Shiny. Can't think of a good name
        self.lipidSummaryCSVString = ""
        
        self.genBonds()
        self.genAdjMatrixAlt()
        self.findCCBonds()
        self.getTransBonds() #this should initialize everything we need to run any of the other methods
        self.getResonanceBonds()
        self.setCentroid()
        self.setLipidSummaryCSV()


    def __str__(self):
        return f"Lipid: {self.lipidID}, with {len(self.cBondList)} cis bonds, and {len(self.tBondList)} trans bonds and detected {len(self.bondErrorList)} error(s)."


    def __repr__(self):
        return f"<Lipid: {self.lipidID}: {len(self.cBondList)} cisBonds, {len(self.tBondList)} trans bonds, {len(self.bondErrorList)} error(s).>"


    def genBonds(self):
        """Generates the full bond matrix.
        
        Bond matrix is the matrix of every atom bonded to each other atom. First step in a process 
        """
        verbose_print("genBonds", v = self.verbose)
        if self.atoms == []: #this should be impossible
            return
        
        self.bondMatrix = [[0 for x in range(len(self.atoms))] for y in range(len(self.atoms))]

        for i in range(len(self.atoms)):
            for j in range(len(self.atoms)):
                self.bondMatrix[i][j] = Bond(self.atoms[i], self.atoms[j], self.verbose)

        self.assignBonds(self.bondMatrix)
        ########### END FUNCTION ###########


    def assignBonds(self, bondMatrix):
        """Assigns bonds to each Atom in the lipid
        
        """

        for i in range(len(bondMatrix)):
            self.atoms[i].bonds = bondMatrix[i]

        self.cleanBond()
        ########### END FUNCTION ###########


    def cleanBond(self):
        """Removes the unlikely bonds from the bond calculations.
        
        This one will come after assign bonds. so we clean the bonds we assigned. Clean as in pruning the bonding that isn't acutally a bond
        """

        for i in range(len(self.atoms)):
            self.atoms[i].cleanBondList()

        self.bondCheck()
        ########### END FUNCTION ###########


    def bondCheck(self):
        """Checks to see that each atom in the lipid is bonded to at least something
        
        Final check to make sure the structure doesn't have obvious errors.
        """

        for i in range(len(self.atoms)):
            if len(self.atoms[i].atomErrors) > 0: #add all the errors from the atom to the lipid error list
                verbose_print(f"errors detected in the atom {self.atoms[i].name}")
                for j in self.atoms[i].atomErrors:
                    self.bondErrorList.append(j)
            
            if self.atoms[i].element == 'C':
                if self.atoms[i].numBonds > 5:
                    verbose_print("error: carbon has more than 5 bonds", v = self.verbose)
                    cError = ("Carbon", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "Too many bonds detected.")
                    self.bondErrorList.append(cError)
                elif self.atoms[i].numBonds == 0:
                    verbose_print("error, carbon with no bonds", v = self.verbose)
                    cError = ("Carbon", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "not bonded") # TODO
                    self.bondErrorList.append(cError)
            
            elif self.atoms[i].element == 'H':
                if self.atoms[i].numBonds > 1:
                    verbose_print("error: Hydrogen has more than 1 bond", v = self.verbose)
                    hError = ("Hydrogen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "Too many bonds detected.")
                    self.bondErrorList.append(hError)
                elif self.atoms[i].numBonds == 0:
                    verbose_print("error, hydrogen with no bonds", v = self.verbose)
                    hError = ("Hydrogen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "not bonded")
                    self.bondErrorList.append(hError)
            
            elif self.atoms[i].element == 'N':
                if self.atoms[i].numBonds > 4:
                    verbose_print("error: Nitrogen has more than 4 bonds", v = self.verbose)
                    nError = ("Nitrogen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "Too many bonds detected.")
                    self.bondErrorList.append(nError)
                elif self.atoms[i].numBonds == 0:
                    verbose_print("error, nitrogen with no bonds", v = self.verbose)
                    nError = ("Nitrogen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "not bonded")
                    self.bondErrorList.append(nError)
            
            elif self.atoms[i].element == 'O':
                if self.atoms[i].numBonds > 3:
                    verbose_print("error: Oxygen has more than 3 bonds", v = self.verbose)
                    oError = ("Oxygen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "Too many bonds detected.")
                    self.bondErrorList.append(oError)
                elif self.atoms[i].numBonds == 0:
                    verbose_print("error, oxygen with no bonds", v = self.verbose)
                    oError = ("Oxygen", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "not bonded")
                    self.bondErrorList.append(oError)
            
            elif self.atoms[i].element == 'P':
                if self.atoms[i].numBonds > 6:
                    verbose_print("error: Phosphorus has more than 6 bonds", v = self.verbose)
                    pError = ("Phosphorus", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "Too many bonds detected.")
                    self.bondErrorList.append(pError)
                elif self.atoms[i].numBonds == 0:
                    verbose_print("error, phosphorus with no bonds", v = self.verbose)
                    pError = ("Phosphorus", self.atoms[i].name, self.atoms[i].serial, self.atoms[i].numBonds, "not bonded")
                    self.bondErrorList.append(pError)
                  
        if len(self.bondErrorList) > 0:
            self.structureError = True
            verbose_print("Errors found in structure.", v = self.verbose) #should be print
            verbose_print("atom, serial number, number of bonds", v = self.verbose) #should be print
            for i in self.bondErrorList:
                verbose_print(i, v = self.verbose) #should be print
        ########### END FUNCTION ###########


    def getBondMatrix(self):
        """
        Things to implement: TODO
        1. Save the bond matrix to a file. Or at least the option to. This will allow for debugging slightly easier.
        2. Because the colours aren't going to stay possible, change the output to say if bonded/etc - NB for not bonded
        
        
        """
        ######################################################
        ####   Making new bond matrix with the elements   ####
        ######################################################
        eleLis = ["--"]   #this doesn't have to be called this, but kept the same as the adjmatrix functions
        
        newBondMatrix = [[None for x in range(len(self.bondMatrix))] for y in range(len(self.bondMatrix))]
        

        for i in range(len(self.bondMatrix)):
            for j in range(len(self.bondMatrix[i])):
                newBondMatrix[i][j] = self.bondMatrix[i][j]
        
        for i in range(len(self.atoms)):  #I feel like I should be able to use  bondMatrix for this, but this is what I had in a different function that works so maybe?
            if len(self.atoms[i].name) == 1:
                atomStr = str(self.atoms[i].element)+str(self.atoms[i].serial)
            else:
                atomStr = str(self.atoms[i].name) # UPDATE 2024-11-12: using this to 
            newBondMatrix[i].insert(0, atomStr) #insert the element as the first element of the list. This is slow, and a deque would be better
        for i in range(len(newBondMatrix)):
            eleLis.append(newBondMatrix[i][0])
        
        newBondMatrix.insert(0, eleLis)
        
        for i in range(1, len(newBondMatrix)):
            for j in range(1, len(newBondMatrix[i])):
                if i == j:
                    newBondMatrix[i][j] = "X"
        
        self.bondMatrixHeader = newBondMatrix
        ###################### END FUNCTION #######################


    def getBondErrors(self):
        """Returns the Lipids Bond Error List
        """
        return self.bondErrorList


    def genAdjMatrixAlt(self):
        """Generates an adjacency matrix based on the cleaned bond list
        
        Third attempt at this. Going to try something silly.
        Basically, list.insert(0,x). This should (although not efficiently) add an item to the first spot in the list.
        
        NOTE 20-12-2023:
        I know this isn't the most efficient way of doing this. This could become a significant problem when there are a lot of lipids 
        being processed. Also, should I save this matrix in memory or no? Currently yes.
        NOTE 2/1/2024:
        Looking for deque to make the add left function faster
        
        """
        #################################
        ### Preparing the bond matrix ###
        #################################
        
        eleLis = ["--"]  #Note: when this was blank, I would add n elements into the first row, but I needed n+1. so, making it -- to begin
        
        self.adjMatrix = [[None for x in range(len(self.atoms))] for y in range(len(self.atoms))]
        
        for i in range(len(self.atoms)):
            for j in range(len(self.atoms[i].bonds)):
                self.adjMatrix[i][j] = self.atoms[i].bonds[j] #assign the bonds to the adjacency matrix
       
        for i in range(len(self.atoms)):
            if len(self.atoms[i].name) == 1:
                atomStr = str(self.atoms[i].element)+str(self.atoms[i].serial)
            else:
                atomStr = str(self.atoms[i].name) #UPDATE: 2024-11-12: using this to make the adjacency matrix match what's in the NGLVieweR

            self.adjMatrix[i].insert(0, atomStr)
        
        for i in range(len(self.adjMatrix)):
            eleLis.append(self.adjMatrix[i][0])
        
        
        self.adjMatrix.insert(0, eleLis)
        
        #######################################
        ###            Pruning              ###
        #######################################
        
        for i in range(1, len(self.adjMatrix)):
            for j in range(1, len(self.adjMatrix[i])):
                if i == j:
                    self.adjMatrix[i][j] = "X"
                else:
                    if self.adjMatrix[i][j] in self.atoms[i-1].cleanBonds:
                        self.adjMatrix[i][j] = self.atoms[i-1].bonds[j-1]
                    else:
                        self.adjMatrix[i][j] = None
        ########### END FUNCTION ###########


    def genCCAdjMatrix(self, AdjMatrix = None, verb = None):
        """Generates an adjacency matrix with just Cis/Trans bonds
        
        
        Two methods for this:
        1. tBondList/cBondList, save the bond information itself in that, and then compare the bonds in those lists to the bonds in the adjacency matrix.
        2. using the tBondList as it is, the string positions, compare that to the bondPos in the adj matrix. change to CIS or TRANS if there.
        
        For this version: take the adjacency matrix, if it's a trans/cis bond, change the label to TRANS or CIS, otherwise none. Print the matrix
        Going to save it as a new matrix though just in case.
        
        
        TODO: Future versions
        
        1. possibly change findCCBonds to put in the individual bonds if they're cis/trans, then just grab it from that.
        2. accept either the self.adjMatrix or a smaller C matrix.
        
        """
        
        if self.tBondList == [] and self.cBondList == []:
            print("tBondList and cBondList are empty. Please run getTransBonds()")
            return
                
        if AdjMatrix is None:
            AdjMatrix = self.adjMatrix
        
        if verb == None:
            verb = self.verbose
        
        
        self.adjCCMatrix = [[None for x in range(len(AdjMatrix))] for y in range(len(AdjMatrix))]
        
        
        for i in range(len(AdjMatrix)):
            for j in range(len(AdjMatrix[i])):
                self.adjCCMatrix[i][j] = AdjMatrix[i][j]
        verbose_print("CC Adj Matrix populated with Adj Matrix", v = verb)
        
        for i in range(1, len(self.adjCCMatrix)):
            for j in range(1, len(self.adjCCMatrix[i])):
                if type(self.adjCCMatrix[i][j]) is not Bond:
                    continue
                
                else: #type is bond
                    cisOrTrans = False
                    for k in self.tBondList:
                        if type(self.adjCCMatrix[i][j]) is not Bond:
                            continue
                        if self.adjCCMatrix[i][j].getBondPos() in k:
                            self.adjCCMatrix[i][j] = "TRANS"  #so for some reason, when I get here it breaks. It puts this string in the position, then for some reason is looking at the position again
                            cisOrTrans = True

                    for k in self.cBondList:
                        if type(self.adjCCMatrix[i][j]) is not Bond:
                            continue
                        if self.adjCCMatrix[i][j].getBondPos() in k:
                            self.adjCCMatrix[i][j] = "CIS"
                            cisOrTrans = True
                #Note: this broke, I assume when I made these lists of tuples. So, trying this way - iterate through the tuple, if there's the bond in it, cis or trans.
                #I know this is very inefficient code, but lets get it to work before I make it pretty
        
                    if cisOrTrans == False:
                        self.adjCCMatrix[i][j] = None
        
        verbose_print("CC Adjacency Matrix", v = verb)
        self.printAdjMatrixTestVersionTwo(self.adjCCMatrix)


    def findCCBonds(self):
        """Finds the C=C double bonds and returns the location of cis or trans bonds within the lipid structure.
        
        Function goal: 
        When called, examine the current lipid structure, finding where the C=C double bonds are (if present). NOTE: if I add a variable tracking C=C double bonds, this would be eaiser. Just check to see if there is a C-C double bond, then continue on. Ifnot return with "no double bonds" or something.

        Once C=C double bonds are found, determine the geometry.

        How to determine the geometry:
        From discussion with Mira:
        1. If it's a cis bond, that means that the functional groups are on the same side of the double bond. And thus the hydrogens should also be on the same side. So, to determien if it's a cis bond, don't need angles, just need the distances - if the hydrogens are sufficiently close, should be cis. if they're farther away, it's trans.
        1.a. so this is brilliant and seems to work. It did when I drew a cis/trans bond, and when looking at FA(18:1)(cis) vs Sph(d18:1)(trans). However, when I looked at the DUPC from charmmgui, an issue became clear. The hydrogens were a different value - so for cis it was 2.3, and trans it was 3.05-3.1 for the hydrogen distances. However, when I did this structure, the hydrogens were 2.39 for cis, 2.4 and 2.1 for trans. So. is this a trans bond? Looking at the structure, the hydrogens are not on the same side of the double bond in most viewing angles. but the carbon chain is. kind of.
        So is this a cis or trans bond? will have to consult literature and mira/thao/etc.
        So 2. Perhaps I need to do two checks - both the distance and the angles between the atoms?
        https://charmm-gui.org/?doc=lecture&module=scientific&lesson=9
        This lesson talks about dihedral angles between 4 atoms, calculating it. So perhaps look into this as a method?


        In the meantime, slap together what I have for the "determining hydrogen distance to determine cis/trans" algorithm
        """
        
        transBond = None
        
        for i in self.atoms:
            if i.element == "C" and i.numBonds != 4:
                verbose_print(f"Atom {i.name} {i.serial} has {i.numBonds} bonds", v = self.verbose)
                self.errorAtomCheck(i)
            elif i.element == "C" and i.totalBondOrder > 4:
                verbose_print(f"Atom {i.name} {i.serial} has a bond order of {i.totalBondOrder}", v = self.verbose)
                self.errorAtomCheck(i)
            elif i.element == "H" and i.numBonds != 1:
                verbose_print(f"Atom {i.name} {i.serial} has {i.numBonds} bonds", v = self.verbose)
                self.errorAtomCheck(i)
            elif i.element == "N" and i.numBonds != 3 and i.numBonds != 4:    #normally this should be 3 with a lone pair (iirc), but the N is likely either 
                verbose_print(f"Atom {i.name} {i.serial} has {i.numBonds} bonds", v = self.verbose)
                self.errorAtomCheck(i)
            elif i.element == "O" and i.numBonds != 2:
                verbose_print(f"Atom {i.name} {i.serial} has {i.numBonds} bonds", v = self.verbose)
                self.errorAtomCheck(i)
            elif i.element == "P" and i.numBonds != 4: 
                verbose_print(f"Atom {i.name} {i.serial} has {i.numBonds} bonds", v = self.verbose)
                self.errorAtomCheck(i)
            

                                                    
            for j in i.cleanBonds:
                if j.bondType == "double":
                    verbose_print(f"Atom {i.name} {i.serial} double bond detected.", v = self.verbose)
                    verbose_print("&&&&&&&&&&&&&&&&&&&&&&&&&&&&&", v = self.verbose)
                    verbose_print(f">>Double bond found between atoms {j.atomA.name}{j.atomA.serial} and {j.atomB.name}{j.atomB.serial}", v = self.verbose)
                    if j.atomA.element == "C" and j.atomB.element == "C":
                        verbose_print(f">>Carbon-carbon double bond between: {j.atomA.name}:{j.atomA.serial}, and, {j.atomB.name}:{j.atomB.serial}:", v = self.verbose)
                        
                        self.isCCBond = True #set this to True here. There's a CC double bond
                        
                        atomAHyd, atomBHyd = None, None
                        atomAHydCount, atomBHydCount = 0, 0

                        verbose_print(f">>{j.atomA.name}, %%%%%", v = self.verbose)
                        for k in j.atomA.cleanBonds:
                            verbose_print(f">>{j.atomA.name} is bonded to: {k.atomB.name}", v = self.verbose)
                            if k.atomB.element == "H":   #TODO: what if two hydrogens?
                                verbose_print(f">>Hydrogen: {k.atomB.name} {k.atomB.serial}", v = self.verbose)
                                atomAHyd = k.atomB
                                atomAHydCount += 1
                        
                        verbose_print(f">>{j.atomB.name}, %%%%%%", v = self.verbose)
                        for k in j.atomB.cleanBonds:
                            verbose_print(f">>{j.atomB.name} is bonded to: {k.atomB.name}", v = self.verbose)
                            if k.atomB.element == "H":
                                verbose_print(f">>Hydrogen: {k.atomB.name} {k.atomB.serial}", v = self.verbose)
                                atomBHyd = k.atomB  #again what if two hydrogens
                                atomBHydCount += 1
                        
                        verbose_print(">> ----------------- ", v = self.verbose)
                        verbose_print(f">>atomAHyd is: {atomAHyd}, and atomAHydCount is: {atomAHydCount}", v = self.verbose)
                        verbose_print(f">>atomBHyd is: {atomBHyd}, and atomBHydCount is: {atomBHydCount}", v = self.verbose)
                        
                        # so an error occurred where in a sphingosine, the C-C bond was short enough to be thought of a C=C. one of the Cs didnt have a hydrogen (it was bonded to 2 Cs, and a C=O), 
                        if atomAHyd is None or atomAHydCount != 1:
                            verbose_print(f">>atomAHyd is None: {atomAHyd}", v = self.verbose)
                            verbose_print(f">>atomAHydCount is: {atomAHydCount}", v = self.verbose)
                            verbose_print(">>Going to further checking", v = self.verbose)
                            if self.checkCCBond(j.atomA, atomAHydCount) == True:
                                #there is an error. so make it proper
                                atomError = (j.atomA.element, j.atomA.name, j.atomA.serial, j.atomA.numBonds, "Double bond with too many hydrogens detected.")
                                self.bondErrorList.append(atomError)
                                j.error = True
                            continue
                        if atomBHyd is None or atomBHydCount != 1:
                            verbose_print(f">>atomBHyd is: {atomBHyd}", v = self.verbose)
                            verbose_print(f">>atomBHydCount is: {atomBHydCount}", v = self.verbose)
                            verbose_print(">>Going to further checking", v = self.verbose)
                            if self.checkCCBond(j.atomB, atomBHydCount) == True:
                                atomError = (j.atomB.element, j.atomB.name, j.atomB.serial, j.atomB.numBonds, "Double bond with too many hydrogens detected.")
                                self.bondErrorList.append(atomError)
                                j.error = True
                            continue
                            

                            
                        verbose_print(f">>{atomAHyd.name} {atomAHyd.serial} and {atomBHyd.name} {atomBHyd.serial}", v = self.verbose)
                        verbose_print(f">> {atomBHyd}", v = self.verbose)
                        verbose_print("", v = self.verbose)
                        

                        tempBond = Bond(atomAHyd, atomBHyd, self.verbose)
                        verbose_print(f">>tempBond {tempBond.name}: with distance: {tempBond.distAB}", v = self.verbose)

                        transBond = self.bondConfig(tempBond.distAB) #true if trans, false if cis
                        bondTuple = (j.getBondPos(),transBond, j.atomA, j.atomB)
                        verbose_print(f">>bond Tuple: {bondTuple}", v = self.verbose)

                        #testing of dihedral angles
                        CCCC, HCCH = self.checkDihedrals(j.atomA)
  
                        # NOTE: so this is where we're gonna multiple checks. So, CCCC is the C-C=C-C dihedral angle. for cis, that should be sp. For trans, should be ap.
                        # if we're getting different results, then a structural error. Add structural error/warning. HCCH is the H-C=C-H dihedral angle, and that should be similar, or at least
                        # the same quadrant as CCCC. If it isn't, that also indicates something is wrong. Therefore:
                        # check 1. CCCC == HCCH. If not, error. Check 
                        # check 2: if transBond == true (trans), is CCCC == ap. If not, error.
                        # check 3: if transbond == False (cis), is CCCC == sp

                        if CCCC != HCCH:
                            atomError = (j.atomA.element, j.atomA.name, j.atomA.serial, j.atomA.numBonds, f"Dihedral angle discrepancy: CCCC ({CCCC}) != HCCH ({HCCH})") 
                            self.bondErrorList.append(atomError)
                            self.structureError = True
                            j.error = True

                        if transBond and CCCC != "ap":
                            atomError = (j.atomA.element, j.atomA.name, j.atomA.serial, j.atomA.numBonds, f"Dihedral angle discrepancy: trans bond detected, but CCCC != ap ({CCCC})")
                            self.bondErrorList.append(atomError)
                            self.structureError = True
                            j.error = True
                        
                        elif not transBond and CCCC != "sp":
                            atomError = (j.atomA.element, j.atomA.name, j.atomA.serial, j.atomA.numBonds, f"Dihedral angle discrepancy: cis bond detected, but CCCC != sp ({CCCC})")
                            self.bondErrorList.append(atomError)
                            self.structureError = True
                            j.error = True

                        self.transBonds.append(bondTuple)
                        
                    else:
                        verbose_print(f">>Double bond detected, but not a carbon-carbon double bond.", v = self.verbose)
                        
                elif j.bondType == "single":
                    continue
                
                elif j.bondType == "self":
                    verbose_print(f"{j.atomA.element} is bonding to another {j.atomB.element}.", v = self.verbose)
                    continue
                elif j.bondType == "long":
                    continue

                elif j.bondType == "short":
                    continue
                elif j.bondType == "resonance":
                    continue
                else:
                    pass
                verbose_print("&&&&&&&&&&&&&&&&&&&&&", v = self.verbose)


        verbose_print(">>>>finished<<<<", v = self.verbose) #should be print
        if self.isCCBond == True:
            return
        elif self.isCCBond == None:
            verbose_print(f"no C=C Bond detected in {self.lipidID}", v = self.verbose) #should be print
            self.isCCBond = False
            return
        else:
            verbose_print(self.isCCBond, "I don't know how I got here, setting to false", v = self.verbose) #should be print
            self.isCCBond = False
            return


    def errorAtomCheck(self, atom):
        """General class for error checking
        """
        
        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print("in Error Atom Check.", v = self.verbose)
        if atom.element == "C":
            elementName = "Carbon"
        elif atom.element == "H":
            elementName = "Hydrogen"
        elif atom.element == "N":
            elementName = "Nitrogen"
        elif atom.element == "O":
            elementName = "Oxygen"
        elif atom.element == "P":
            elementName = "Phosphorus"
        
        verbose_print(f">Error {elementName} Check. {atom.name} {elementName} had a different number of bonds than expected.", v = self.verbose)
        verbose_print(f">Checking bond order: {atom.totalBondOrder}", v = self.verbose)
        
        atom.assignNeighbours()

        kNearNeighbour = [None for x in range(len(atom.nearestBonds))]
        for i in range(len(atom.nearestBonds)):
            kNearNeighbour[i] = atom.nearestBonds[i]
        
        doubleBond = False
        resonanceBond = False
        atomLongLenCount = 0
        atomShortLenCount = 0
        
        index = 0
        while index < len(kNearNeighbour):
            if len(kNearNeighbour) < 0 or index < 0:
                #print("len(kNearNeighbour) or index are less than 0, exiting")
                break

            value = kNearNeighbour[index]
            if value.bondType == "self":
                kNearNeighbour.pop(index)
                if index > 0:
                    index -= 1
                continue
            if value.bondType == "double":
                doubleBond = True
            if value.bondType == "resonance":
                resonanceBond = True
            if value.distAB > 2.2 or value.bondType == "long": #note: saw that if its a C-P bond, this can be 2.2A.
                atomLongLenCount += 1
                kNearNeighbour.pop(index)
                index -= 1
                continue
            if value.bondType == "short":
                atomShortLenCount += 1
                kNearNeighbour.pop(index)
                index -= 1
                continue
            index += 1
        
        verbose_print(f">Pruned list of nearest neighbours: {kNearNeighbour}, how many are there: {len(kNearNeighbour)}", v = self.verbose)   # TODO FIX: noticed that I was getting the values twice. double check that
        verbose_print(f">Double bonds present: {doubleBond}", v = self.verbose)
        verbose_print(f">Resonance bonds present: {resonanceBond}", v = self.verbose)
        verbose_print(f">Original clean bond list: {atom.cleanBonds}", v = self.verbose)
        
        
        if atom.element == "C":
            self.errorCarbonCheckMini(atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount)
        elif atom.element == "H":
            self.errorHydrogenCheckMini(atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount)
        elif atom.element == "N":
            self.errorNitrogenCheckMini(atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount)
        elif atom.element == "O":
            self.errorOxygenCheckMini(atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount)
        elif atom.element == "P":
            self.errorPhosphorusCheckMini(atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount)


    def errorCarbonCheckMini(self, atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount):
        """method gets called when its a C without 4 bonds.

        for any C atom without the correct number of bonds (correct being 4 in this case)
        """
        verbose_print("in errorCarbonCheckMini", v = self.verbose)

        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print(f">ErrorCarbonCheck. {atom.element} Carbon did not have enough bonds at only {atom.numBonds}. Checking nearest neighbours. {kNearNeighbour}", v = self.verbose)
        
        
        if len(kNearNeighbour) < 1:
            verbose_print(">Only self bonds detected. Error in structure", v = self.verbose)    #update March 4 2026: remove, and replace with Not Bonded
            strError = ("Carbon", atom.name, atom.serial, atom.numBonds, "Not bonded.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        elif len(kNearNeighbour) <= 3:
            verbose_print(f">There are 3 or fewer bonds on the {atom.element}, with a bond order of: {atom.totalBondOrder}.", v = self.verbose)
            if atom.totalBondOrder < 4:
                verbose_print(f">Bond order less than 4, indicating not enough bonds.", v = self.verbose)
                if not doubleBond and not resonanceBond:
                    verbose_print(f">no double bonds or resonance bonds detected. There is likely an error in the structure. Please check to confirm the structure is correct.", v = self.verbose)
                elif doubleBond and not resonanceBond:
                    verbose_print(f">double bond detected, but insufficient bond order. There is likely an error in the structure. Please check to confirm the structure is correct.", v = self.verbose)
                elif not doubleBond and resonanceBond:
                    verbose_print(f">potential resonance bonding detected, but insufficient bond order. There is likely an error in the structure. Please check to confirm the structure is correct.", v = self.verbose)
                elif doubleBond and resonanceBond:
                    verbose_print(f">double bond and resonance bonds detected, however, insufficent bond order. There is likely an error in the structure. Please confirm structure is correct.", v = self.verbose)
                kNNError = ("Carbon", atom.name, atom.serial, atom.numBonds, "Too few bonds detected.")
                self.bondErrorList.append(kNNError)
                self.structureError = True
                verbose_print(">ERROR LOGGED", v = self.verbose)
                verbose_print("##############################################################################################", v = self.verbose)

                # I'm getting a lot of carbon "not enough bonds" errors, situation, glycerol to fatty chain. O-C(-O)-C. the two oxygens are supposed to be either double and single bond, or both resonance
                # But what I'm seeing is that one is single bond, the other is resonance bond, resulting in a bond order of 3.5. So maybe switch this to be "bond order 3.5-4.5 with resonance bond, possibly okay"
                return True
            elif atom.totalBondOrder == 4: 
                verbose_print(f">bond order four or higher, possibly okay.", v = self.verbose)
                verbose_print("##############################################################################################", v = self.verbose)
                return False
        elif len(kNearNeighbour) == 5:
            verbose_print(f">There are 5 bonds on the {atom.element}.", v = self.verbose)
            
            if atom.charge == "1" or atom.charge == "1+":
                verbose_print(f">there is a positive charge, so possibly okay.", v = self.verbose)
                return False
            else:
                verbose_print(f">there is no charge specified, or charge implies not 5 bonds. Likely an error.", v = self.verbose)
                strError = ("Carbon", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.")

                self.bondErrorList.append(strError)
                self.structureError = True
                verbose_print(">ERROR LOGGED", v = self.verbose)
                verbose_print("##############################################################################################", v = self.verbose)
                return True
        if atom.totalBondOrder > 4: # for if the bond order is too high, error?
            verbose_print(f">Bond order greater than 4, with {len(kNearNeighbour)}.", v = self.verbose)
            strError = ("Carbon", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.") # - Bond order too high")
            self.bondErrorList.append(strError)
            self.structureError = True

        verbose_print("##############################################################################################", v = self.verbose)
        #Note: this error check is for a C without the right number of bonds. If its 3 bonds becuase it has a double bond, or at least, in theory


    def errorHydrogenCheckMini(self, atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount):
        """Method to check Hydrogen atoms with a different number of bonds than 1.
        """

        verbose_print("in errorHydrogenCheckMini", v = self.verbose)
        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print(f">Error Hydrogen Check. {atom.name} Hydrogen had a different number of bonds than expected.", v = self.verbose)
        

        if len(kNearNeighbour) < 1:
            verbose_print(">Only self bonds detected. Error in structure.", v = self.verbose)   #update March 4 2026: remove, and replace with Not Bonded
            strError = ("Hydrogen", atom.name, atom.serial, atom.numBonds, "Not bonded.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) > 1:
            verbose_print(">Hydrogen has too many bonds. Error in structure.", v = self.verbose)
            strError = ("Hydrogen", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if doubleBond or resonanceBond:
            verbose_print(">Hydrogen with either a double bond or a resonance double bond. Check structure.", v = self.verbose)
            strError = ("Hydrogen", atom.name, atom.serial, atom.numBonds, "Double or resonance bond which should not occur.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True


    def errorNitrogenCheckMini(self, atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount):
        """Method to check Nitrogen atoms without 3 or 4 bonds.
        
        For a Nitrogen atom without 3 or 4 bonds. 
        """

        verbose_print("in errorNitrogenCheckMini", v = self.verbose)
        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print(f">Error Nitrogen Check. {atom.name} Nitrogen had a different number of bonds than expected.", v = self.verbose)
        
        
        if len(kNearNeighbour) < 1:
            verbose_print(">Only self bonds detected. Error in structure", v = self.verbose)    #update March 4 2026: remove, and replace with Not Bonded
            strError = ("Nitrogen", atom.name, atom.serial, atom.numBonds, "Not bonded.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) < 2:
            verbose_print(f">Too few bonds detected. Please check structure.", v = self.verbose)
            strError = ("Nitrogen", atom.name, atom.serial, atom.numBonds, "Too few bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) > 5:
            verbose_print("Too many bonds. Please check structure.", v = self.verbose)
            strError = ("Nitrogen", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True


    def errorOxygenCheckMini(self, atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount):
        """Method to check Oxygen atoms without 2 bonds (either more or fewer than this).
        
        For an Oxygen atom with XXXX
        """

        verbose_print("in errorOxygenCheckMini", v = self.verbose)
        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print(f">Error Oxygen Check. {atom.name} Oxygen had a different number of bonds than expected.", v = self.verbose)
        
        
        if len(kNearNeighbour) < 1:
            verbose_print(">Only self bonds detected. Error in structure", v = self.verbose)    #update March 4 2026: remove, and replace with Not Bonded
            strError = ("Oxygen", atom.name, atom.serial, atom.numBonds, "Not bonded.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) < 2:
            # In theory, if my math is correct, this means there is just one bond. Check if it's a double/resonance bond. Then it might be okay.
            if atom.totalBondOrder < 2:
                # 1 nearest neighbour, and total bond order less than 2.
                if not doubleBond and not resonanceBond:
                    verbose_print(f">One or fewer bonds detected, with no double bonds, nor resonance bonds. Bond order is less than 2 (bond order: {atom.totalBondOrder}). Please double check structure.", v = self.verbose)
                    strError = ("Oxygen", atom.name, atom.serial, atom.numBonds, "Too few bonds detected.")
                    self.bondErrorList.append(strError)
                    self.structureError = True
                    verbose_print(">ERROR LOGGED", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return True
                if resonanceBond:
                    # so, the total bond order should be 1.5 if it's a resonance bond. So this could potentially be okay.
                    verbose_print(f">potential resonance bond detected. Should be okay.", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
            elif atom.totalBondOrder == 2:
                if doubleBond:
                    verbose_print(f">Double bond detected. Should be okay.", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
                else:
                    verbose_print(f"> bond order 2, but no double bonds detected. Unsure how this occurred. Perhaps error in structure? Please check structure.", v = self.verbose)
                    strError = ("Oxygen", atom.name, atom.serial, atom.numBonds, "Bond order discrepancy - missing double bond")
                    self.bondErrorList.append(strError)
                    self.structureError = True
                    verbose_print(">ERROR LOGGED", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return True
            elif atom.totalBondOrder > 2:
                verbose_print(f">Bond order greater than 2 (bond order {atom.totalBondOrder}, which should not occur with fewer than 2 bonds. Please check structure.", v = self.verbose)
                strError = ("Oxygen", atom.name, atom.serial, atom.numBonds, "Bond order discrepancy - bond order too high.")
                self.bondErrorList.append(strError)
                self.structureError = True
                verbose_print(">ERROR LOGGED", v = self.verbose)
                verbose_print("##############################################################################################", v = self.verbose)
                return True
        if len(kNearNeighbour) > 2:
            verbose_print(f">Too many bonds detected. Bond order: {atom.totalBondOrder}. Please check structure.", v = self.verbose)
            strError = ("Oxygen", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True


    def errorPhosphorusCheckMini(self, atom, kNearNeighbour, doubleBond, resonanceBond, atomLongLenCount):
        """Method to check Phosphorus without 4 bonds (too many or too few).
        
        for a P atom with
        """

        verbose_print("in errorPhosphorusCheckMini", v = self.verbose)
        verbose_print("##############################################################################################", v = self.verbose)
        verbose_print(f">ErrorPhosphorusCheck. {atom.name} Phosphorus had a different number of bonds than expected.", v = self.verbose)
        
        
        if len(kNearNeighbour) < 1:
            verbose_print(">Only self bonds detected. Error in structure", v = self.verbose)    #update March 4 2026: remove, and replace with Not Bonded
            strError = ("Phosphorus", atom.name, atom.serial, atom.numBonds, "Not bonded.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) <= 3:
            verbose_print(f">There are 3 or fewer bonds on the {atom.element}, with a bond order of: {atom.totalBondOrder}.", v = self.verbose)
            if atom.totalBondOrder < 5:
                verbose_print(f">Bond order less than 5. Expected a bond order of 5 (either 3 single and 1 double, or 2 single and 2 resonance double), indicating not enough bonds.", v = self.verbose)
            if not doubleBond and not resonanceBond:
                verbose_print(f">No double or resonance bonds detected. There is likely an error in the structure. Please check to confirm structure is correct.", v = self.verbose)
            if atom.totalBondOrder == 5:
                if not doubleBond and resonanceBond:
                    verbose_print(f">Bond order of 5, with resonance bonds detected. Possibly okay.", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
                elif doubleBond and not resonanceBond:
                    verbose_print(f">Bond order of 5, with double bond(s) detected. Possibly okay.", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
                elif doubleBond and resonanceBond:
                    verbose_print(f">Bond order of 5, with double bond(s) and resonance bond(s) detected. Possibly okay, but double check structure.", v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
                elif not doubleBond and not resonanceBond:
                    verbose_print(f">Bond order of 5, with no double bonds or resonance bonds. Possibly okay, but double check structure." , v = self.verbose)
                    verbose_print("##############################################################################################", v = self.verbose)
                    return False
            strError = ("Phosphorus", atom.name, atom.serial, atom.numBonds, "Too few bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True
        if len(kNearNeighbour) > 4:
            verbose_print(f">There are more than 4 bonds on the {atom.element}, with a bond order of: {atom.totalBondOrder}. Expected 4 bonds with a bond order of 5.", v = self.verbose)
            verbose_print(f">Please double check the lipid structure.", v = self.verbose)
            strError = ("Phosphorus", atom.name, atom.serial, atom.numBonds, "Too many bonds detected.")
            self.bondErrorList.append(strError)
            self.structureError = True
            verbose_print(">ERROR LOGGED", v = self.verbose)
            verbose_print("##############################################################################################", v = self.verbose)
            return True


    def checkCCBond(self, atomError, hydrogenCount):
        """
        
        
        This method is to be called when there's something suspicious in the finding of C=C bonds. Perhaps in an updated better version, any C=C would be checked like this.
        
        """
        
#        print("CheckCCBOnd")
#        print("TODO MAKE THIS TO CHECK EXTRA FEATURES OF THE BOND")
        verbose_print(f"atom: {atomError}, number of hydrogens {hydrogenCount}", v = self.verbose)
        verbose_print(f"atom {atomError.name}, has {atomError.numBonds} bonds", v = self.verbose)
        #for i in atomError.cleanBonds:
        #    print(i)
            
                                
        if hydrogenCount == 0:
            verbose_print(f"Detected {hydrogenCount} (0) hydrogen atoms on atom {atomError}", v = self.verbose)
            #so to get here, needs to have a C=C bond, or at least a C-C bond that's short enough to be potentially a C=C bond, but no hydrogens.
            #This could happen if there are other functional groups on the atom. Something like:
            #
            #        H      Cl
            #         \    /
            #          C==C*
            #         /    \
            #     ...C      C
            #
            #The above would pull this error. So, the chains are on the same side, but the Cl is on opposite sides. how to deal with this?
            #TODO FIX THIS - perhaps check # near neighbours/atoms around this one. If it's more than 3, error? because that means too many bonds, but just they aren't hydrogens.
                                                                                          
            #do something
        
        elif hydrogenCount == 2:
            verbose_print(f"There were {hydrogenCount} (2) hydrogens detected. This implies that this is either at the end of the chain and thus"
                  + " there is no distinction between cis/trans, or there is a mistake in the atom placement.", v = self.verbose)
            #is this the end of the chain or a mistake? end of chain should have 3 bonds
            if atomError.numBonds >= 5:  #just an error
                verbose_print(f"Error, {atomError} has too many bonded atoms at {atomError.numBonds}", v = self.verbose)
                if self.structureError == False:
                    self.stuctureError = True
                return True
                #### return something? set a flag so that the bond that's the error is listed as an erroneous bond
                
                
            elif atomError.numBonds == 4:    #so 4 atoms bonded. since the double bond is supposed to be two bonds, this means there are 5 bonds, and thus this can't happen
                verbose_print(f"{atomError.numBonds} (4) numer of atoms bonded to {atomError}. Should not be a double bond.", v = self.verbose)
                if self.structureError == False:
                    self.structureError = True
                verbose_print(f"ERROR LOGGED", v = self.verbose)
                return True
            
            
            elif atomError.numBonds == 3:    #this condition: hydrogen count 2, with 1 other carbon bond. So, likley end of chain
                verbose_print(f"{atomError.numBonds} (3) atoms bonded to {atomError}. Likely the end of the chain. Cis/Trans not appropriate", v = self.verbose)
                return False


        elif hydrogenCount == 3:
            #print("in checkCCBond. hydrogen Count == 3.")
            verbose_print("in checkCCBond, with a hydrogen count == 3. Thus should be at the end of the chain.")
            carbonCount = 0
            for bnd in atomError.cleanBonds:
                if bnd.atomB.element == "C":
                    carbonCount += 1  #count the number of carbons. If more than 1, definitely error
            if carbonCount > 1:
                verbose_print(f"found {carbonCount} number of carbons bonded to {atomError}. With the 3 hydrogens, this is too many atoms. Error detected.", v = self.verbose)
                return True
            elif carbonCount < 1:
                verbose_print(f"found {carbonCount} (0) carbons bonded to {atomError}. This is impossible, seeing as how there must have been a Carbon carbon double bond to get to this point. Something very odd is happening. Error", v = self.verbose)
                return True
            else: #carbonCount = 1. So one carbon (double bonded).
                verbose_print(f"found {carbonCount} (1) carbon bonded to {atomError}. The 3 hydrogens imply this is the end of the chain, but with too many bonds, this should not be a double bond. Please double check structure (specifically, the distance between this atom and the previous carbon in the chain should be a single bond). Error/warning.", v = self.verbose)
                return True


    def bondConfig(self, bondDist):
        """Returns the predicted bond configuration. True is trans, False is cis.
        
        Using distance metric between the hydrogens, determine if it's a cis or trans bond
        """

        if bondDist > 2.9:
            verbose_print(">>>Bond distance greater than 2.9, probably TRANS", v = self.verbose)
            return True

        verbose_print(">>>Bond distance less than 2.89, probably CIS", v = self.verbose) #note: if it is less than 2.9, it should come here. it's already returned if it's > 2.9.
        return False


    def getTransBonds(self):
        if self.isCCBond == False:
            verbose_print("no C=C bonds were detected, exiting getTransBonds()", v = self.verbose) #should be print
            return
        if self.transBonds == [] or self.isCCBond == None:
            verbose_print("please run findCCBonds()", v = self.verbose) #should be print
            return
        
        for i in self.transBonds:
            if i[1] == True:
                tBondTuple = (i[0], i[2], i[3])
                self.tBondList.append(tBondTuple)
            elif i[1] == False:
                cBondTuple = (i[0], i[2], i[3])
                self.cBondList.append(cBondTuple)
    
        verbose_print("trans bonds at position(s):", self.tBondList, v = self.verbose) #should be print
        verbose_print("cis bonds at position(s):", self.cBondList, v = self.verbose) #should be print


    def get_atoms(self, to_dict=True):
        """Return a list of all atoms.
        
        If to_dict is True, each atom is represented as a dictionary. Otherwise,
        a list of Atom objects is returned.
        """
        if to_dict: return [x.__dict__ for x in self.atoms]
        else: return self.atoms
        ########### END FUNCTION #############


    def makePDB(self):
        """ make and return a string representation of the PDB file
        
        Maybe I should also save it to a file, but I think that can be later.
        Make pdb, and then write pdb as two methods.
        
        algo: make a CHARMM-GUI/avogadro style PDB
        call: make the header
        for all the atoms in the lipid, get their self.line (printLine() method returns it)
        Footer - maybe a new function,  but it's just "END\n"
        
        """
        header = self.makePDBHeader()
        atomBlock = self.makePDBAtomBlock()
        
        end = "END"
        
        pdbString = header + atomBlock + end
        
        return pdbString


    def makePDBHeader(self):
        """
        PDB file format: https://www.wwpdb.org/documentation/file-format-content/format33/sect2.html
        
        template for what the header should be:
        
                 1         2         3         4         5         6         7         8
        12345678901234567890123456789012345678901234567890123456789012345678901234567890
        HEADER    LIPID (lipidID). GENERATED ON (YYYY-MM-DD)
        TITLE     STRUCTURE OF LIPID (lipidID) FOR MOLECULAR SIMULATION PURPOSES
        AUTHOR    G.S.V.McDowell,M.Cuperlovic-Culf,National Research Council of Canada
        
        """
        strFormat = ""
        s = self.lipidID.upper()
        today = date.today()
        d = today.strftime("%Y-%m-%d")
        
        strFormat += "HEADER    LIPID: '" + s + "', GENERATED ON: " + d +"\n"
        strFormat += "TITLE     STRUCTURE OF LIPID: '" + s + "', FOR MOLECULAR SIMULATION PURPOSES\n"
        strFormat += "AUTHOR    G.S.V.MCDOWELL,M.CUPERLOVIC-CULF,NATIONAL RESEARCH COUNCIL OF CANADA\n"
        
        return strFormat


    def makePDBAtomBlock(self):
        """ make the atom block for a PDB file.
        
        """
        atomBlock = ""
        for a in self.atoms:
            atomBlock += a.printLine()
        
        return atomBlock


    def genPosBondBondedMatrix(self, verb = None):
        """
        generate the bond-position matrix. For printing to screen and writing to file purposes.
        
        checks the bond matrix to write (make sure it's made)                
        """


        if self.bondMatrixHeader is None or self.bondMatrixHeader == []:
            print(f"Bond Matrix is empty. {self.bondMatrixHeader}. Please run getBondMatrix() to populate bond matrix, and try again. \n"
                  +"Example useage: \n"
                  +"$ <PDB>.seqDict[""<Lipid of interest>""].getBondMatrix() \n"
                  +"$ <PDB>.seqDict[""<Lipid of interest>""].genPosBondMatrix()")
            return
        
        if verb == None:
            verb = self.verbose
        
        self.bondMatrixBondedPos = [[None for x in range(len(self.bondMatrixHeader))] for y in range(len(self.bondMatrixHeader))]
        
        for i in range(len(self.bondMatrixHeader)):
            for j in range(len(self.bondMatrixHeader[i])):
                self.bondMatrixBondedPos[i][j] = self.bondMatrixHeader[i][j]

        for i in range(len(self.bondMatrixBondedPos)):
            for j in range(len(self.bondMatrixBondedPos[i])):
                if self.bondMatrixBondedPos[i][j] is None:
                    if i == j:
                        self.bondMatrixBondedPos[i][j] = "XQ"
                    else:
                        self.bondMatrixBondedPos[i][j] = "-"
                elif self.bondMatrixBondedPos[i][j] is not None:
                    if self.bondMatrixBondedPos[i][j] == "X":
                        self.bondMatrixBondedPos[i][j] = "[X]"
                    else:
                        try:
                            bondStr = ""
                            if not self.bondMatrixBondedPos[i][j].bonded:
                                bondStr += "NB"

                            bondStr += "[" + str(self.bondMatrixBondedPos[i][j].bondPos) + "]"
                            self.bondMatrixBondedPos[i][j] = bondStr
                        except AttributeError:
                            self.bondMatrixBondedPos[i][j] = "[" + self.bondMatrixBondedPos[i][j] + "]"

        verbose_print(f"post fix, bondMatrixBondedPos: \n ")
        
        self.printBondMatrixVersionTwo(self.bondMatrixBondedPos)


    def matrixToShinyString(self, matrixToString = None):
        """
        Shiny method for matrix strings. Idea is to get rid of the previous bunches of methods that are roughly the same - all the to string methods for the adj matrices
        Use this to get rid of the redundancies.

        input: matrixToString. This is going to represent the matrix that will be printed to the string. So, if it's the bond matrix, this method should get sent the bond matrix.
        Element trimmed matrix? the same.

        Note: the matrix I get here should be already be in the format we want
        
        i.e., if it's the binary matrix, should already be in 1/0s. distance matrix, already be in the distances, or the text.

        -- C1  C2  C3
        C1  x   1   0
        C2  1   x   1
        C3  0   1   x

        So all of this should be in place already, so the string is just the str representation of each of these elements
        """
        
        if matrixToString is None:
            if self.adjMatrix is None or self.adjMatrix == []:
                print("No Matrix given, and Adj Matrix is Blank")
                return
            matrixToString = self.adjMatrix

        # Make the string from the matrix

        matStr = ""

        for i in range(len(matrixToString)):
            for j in range(len(matrixToString[i])):
                if type(matrixToString[i][j]) is str:
                    matStr += matrixToString[i][j]
                else:
                    matStr += str(matrixToString[i][j])

                if j < len(matrixToString[i])-1:
                    matStr += ","
            if i < len(matrixToString)-1:
                matStr += "\n"
        
        return matStr
        #### END FUNCTION matrixToShinyString ####


    def bondOrderAdjMatrixShiny(self, matrixIn = None):
        """
        Method: take in a matrix, be it the adjacency matrix, or one of the trimmed matrices, and then make the bond order matrix.
        This then will be sent to the matrixToShinyString function.

        Method takes in: matrix or None. 
        returns:

        -- C1   H2   H3   C2   H4   H5
        C1 x   1.0  1.0  2.0   0     0
        H2 1.0  x    0    0    0     0
        H3 1.0  0    x    0    0     0
        C2 2.0  0    0    x   1.0   1.0
        H4 0    0    0   1.0   x     0
        H5 0    0    0   1.0   0     x

        or more specifically:
        [['--', 'C1', 'H2', 'H3', 'C2', 'H4', 'H5'],
         ['C1', 'X' '1.0', '1.0', '2.0', '0', '0'],
         ['H2', '1.0', 'X', '0', '0','0','0'],
         ['H3', '1.0', '0', 'X', '0', '0', '0'],
         ['C2', '2.0', '0', '0', 'X', '1.0', '1.0'],
         ['H4', '0', '0', '0', '1.0', 'X', '0'],
         ['H5', '0', '0', '0', '1.0', '0', 'X']]

        This will then send to the matrixToShinyString to get the string representation for Shiny

        Recall: this is Adj Matrix (as of now). Trimmed AdjMatrix should be the same format.
        
        [['--', 'O1', 'P2', 'O3', 'O4', 'O5'],
         ['O1', 'X', <Bond: [O.1-P.2]>, None, None, None],
         ['P2', <Bond: [P.2-O.1]>, 'X', <Bond: [P.2-O.3]>, <Bond: [P.2-O.4]>, <Bond: [P.2-O.5]>],
         ['O3', None, <Bond: [O.3-P.2]>, 'X', None, None],
         ['O4', None, <Bond: [O.4-P.2]>, None, 'X', None],
         ['O5', None, <Bond: [O.5-P.2]>, None, None, 'X']]
        
        """

        if matrixIn is None:
            if self.adjMatrix is None or self.adjMatrix == []:
                print("No Matrix given, and adj matrix is blank")
                return
            matrixIn = self.adjMatrix

        # Copy the matrix into the bond order matrix
        BOAdjMatrix = [[None for x in range(len(matrixIn))] for y in range(len(matrixIn))] #make the blank matrix

        if len(matrixIn) == 1:
            return self.matrixToShinyString(matrixIn)
        
        for i in range(len(matrixIn)):
            for j in range(len(matrixIn[i])):
                #so here. In other methods, I would copy over everything 1:1, and then prune/change later. But going to try to just do it one time here
                if type(matrixIn[i][j]) is str:
                    #if it's string, should be either '--', CX, HY, OZ, P... etc, or X for the cross.
                    BOAdjMatrix[i][j] = matrixIn[i][j]
                elif type(matrixIn[i][j]) is type(None):
                    BOAdjMatrix[i][j] = 0
                elif type(matrixIn[i][j]) is Bond:
                    BOAdjMatrix[i][j] = matrixIn[i][j].bondOrder

        return self.matrixToShinyString(BOAdjMatrix)


    def binAdjMatrixShiny(self, matrixIn = None):
        """
        Method takes in a matrix (or use the default adjMatrix matrix), and turns it into a binary matrix. This will then be sent to matrixToShinyString

        returns
        -- C1 H2 H3 C2 H4 H5
        C1 x  1  1  1  0  0
        H2 1  x  0  0  0  0
        H3 1  0  x  0  0  0
        C2 1  0  0  x  1  1
        H4 0  0  0  1  x  0
        H5 0  0  0  1  0  x
        Or more specifically, this as a csv string after matrixToShinyString
        
        """

        if matrixIn is None:
            if self.adjMatrix is None or self.adjMatrix == []:
                print("No Matrix given, and adj matrix is blank")
                return
            matrixIn = self.adjMatrix

        if len(matrixIn) == 1:
            return self.matrixToShinyString(matrixIn)
        
        # copy the matrix into the binary adjacency matrix
        BINAdjMatrix = [[None for x in range(len(matrixIn))] for y in range(len(matrixIn))] # make blank bin matrix

        for i in range(len(matrixIn)):
            for j in range(len(matrixIn[i])):
                #similar to bond order, instead of copying the entire matrix then pruning, going to try to prune as we go.
                if type(matrixIn[i][j]) is str: #if it's a string, so eithe r'--'. 'C' 'X' etc
                    BINAdjMatrix[i][j] = matrixIn[i][j]
                elif type(matrixIn[i][j]) is type(None):
                    BINAdjMatrix[i][j] = 0
                elif type(matrixIn[i][j]) is Bond:
                    BINAdjMatrix[i][j] = 1

        return self.matrixToShinyString(BINAdjMatrix)


    def distMatrixShiny(self, matrixIn = None):
        """
        Method to take in a matrix, or XXXX and turns it into the distance matrix.

        X      N5      C12
        N5     x      [1.52]
        C12  [1.52]     x

        Note. So in this case, we're going to look at the bondMatrix, bondMatrixHeader.

        bond matrixheader
        [['--', 'O1',              'P2',              'O3',              'O4',              'O5'              ],
         ['O1', 'X',               <Bond: [O.1-P.2]>, <Bond: [O.1-O.3]>, <Bond: [O.1-O.4]>, <Bond: [O.1-O.5]> ],
         ['P2', <Bond: [P.2-O.1]>, 'X',               <Bond: [P.2-O.3]>, <Bond: [P.2-O.4]>, <Bond: [P.2-O.5]> ],
         ['O3', <Bond: [O.3-O.1]>, <Bond: [O.3-P.2]>, 'X',               <Bond: [O.3-O.4]>, <Bond: [O.3-O.5]> ],
         ['O4', <Bond: [O.4-O.1]>, <Bond: [O.4-P.2]>, <Bond: [O.4-O.3]>, 'X',               <Bond: [O.4-O.5]> ],
         ['O5', <Bond: [O.5-O.1]>, <Bond: [O.5-P.2]>, <Bond: [O.5-O.3]>, <Bond: [O.5-O.4]>, 'X'               ]]

        So first, going to assume that the matrix that comes in, be it an element saved/regular, is in the bond matrix header format.
        Take this, and get the distance metric for each of the items in it.
        
        """

        if matrixIn is None:
            if self.bondMatrixHeader is None or self.bondMatrixHeader == []:
                print("Bond Matrix header is None, running getBondMatrix()") #note, maybe I should redo this here, but I'll just use this way now
                self.getBondMatrix()
            matrixIn = self.bondMatrixHeader

        if len(matrixIn) == 1:
            return self.matrixToShinyString(matrixIn)
        
        distMatrixShiny = [[None for x in range(len(matrixIn))] for y in range(len(matrixIn))] # make blank distance matrix

        for i in range(len(matrixIn)):
            for j in range(len(matrixIn[i])):
                #same as above, instead of copying the matrix then adjusting, going to adjust as we go.
                if type(matrixIn[i][j]) is str:
                    distMatrixShiny[i][j] = matrixIn[i][j] #for this, should only be atom names/number, and X
                elif type(matrixIn[i][j]) is type(None): #shouldn't be here, but maybe with some of the smaller matrices
                    distMatrixShiny[i][j] = 0
                elif type(matrixIn[i][j]) is Bond:
                    # bond, report the distance as a string. But if not bonded due to length, note as "NB". see genDistbondMAtrix for the code
                    distMatrixShiny[i][j] = ""
                    
                    if not matrixIn[i][j].bonded: #if it's not a bond
                        distMatrixShiny[i][j] = "NB-"
                    distMatrixShiny[i][j] += str(f"{matrixIn[i][j].bondType[:2]}").upper() + "[" + str(f"{matrixIn[i][j].distAB:.5}") + "]"

        return self.matrixToShinyString(distMatrixShiny)


    def cisTransMatrixShiny(self, matrixIn = None):
        """
        Method to take in a matrix, or use the standard adj matrix to turn it into a matrix that displays cis/trans.
        X   C1   C2   C3     C4
        C1  x   Cis    0      0
        C2 cis   x     0      0
        C3  0    0     x    trans
        C4  0    0   trans    x

        Steps: go from adj matrix, or matrix in (none/bond), to a matrix where cis/trans bond.
        send that matrix to matrixToShinyString

        Recall: this is Adj Matrix (as of now). Trimmed AdjMatrix should be the same format.
        
        [['--', 'O1', 'P2', 'O3', 'O4', 'O5'],
         ['O1', 'X', <Bond: [O.1-P.2]>, None, None, None],
         ['P2', <Bond: [P.2-O.1]>, 'X', <Bond: [P.2-O.3]>, <Bond: [P.2-O.4]>, <Bond: [P.2-O.5]>],
         ['O3', None, <Bond: [O.3-P.2]>, 'X', None, None],
         ['O4', None, <Bond: [O.4-P.2]>, None, 'X', None],
         ['O5', None, <Bond: [O.5-P.2]>, None, None, 'X']]
        
        """

        if self.tBondList == [] and self.cBondList == []:
            print("tBondList and cBondList are empty. Running getTransBonds")
            self.getTransBonds()
            if self.tBondList == [] and self.cBondList == []:
                print("after running getTransBonds(), tBondList and cBondList are still empty. Exiting")
                return None
        

        if matrixIn is None:
            if self.adjMatrix is None or self.adjMatrix == []:
                print("adj Matrix is none")
                return
            matrixIn = self.adjMatrix

        if len(matrixIn) == 1:
            return self.matrixToShinyString(matrixIn)
        
        ctMatrix = [[None for x in range(len(matrixIn))] for y in range(len(matrixIn))]

        for i in range(len(matrixIn)):
            for j in range(len(matrixIn[i])):
                if type(matrixIn[i][j]) is str:
                    #this should be for the column/row titles, and X for the cross
                    ctMatrix[i][j] = matrixIn[i][j]
                elif type(matrixIn[i][j]) is type(None):
                    ctMatrix[i][j] = 0
                else:
                    #so what is left are just the bonded atoms
                    if matrixIn[i][j].bondSymbol == "CC" and matrixIn[i][j].bondType == "double": #so if its a Carbon Carbon double bond
                        
                        # for each element in tBondList, compare the current matrixIn[i][j]'s bond pos with that element. if it's in there, then it's a trans bond.
                        for k in self.tBondList:
                            if matrixIn[i][j].bondPos in k:
                                ctMatrix[i][j] = "TRANS"
                                continue
                        for k in self.cBondList:
                            if matrixIn[i][j].bondPos in k:
                                ctMatrix[i][j] = "CIS"
                                continue
                        
                    else:
                        ctMatrix[i][j] = 0

        return self.matrixToShinyString(ctMatrix)


    def elementSaveAdjMatrixShiny(self, elementToSave = None):
        """
        Method to call for 
        """
        if elementToSave is None or elementToSave == "All":
            return self.adjMatrix

        return self._elementSaveMatrixShiny(self.adjMatrix, elementToSave)


    def elementSaveBondMatrixShiny(self, elementToSave = None):
        """

        """
        if self.bondMatrixHeader == []:
            self.getBondMatrix()
        
        if elementToSave is None or elementToSave == "All":
            return self.bondMatrixHeader

        return self._elementSaveMatrixShiny(self.bondMatrixHeader, elementToSave)


    def _elementSaveMatrixShiny(self, matrixIn, elementToSave = None):
        """
        Maybe this will be deleted/changed, but the idea is, this is a redo of the element save matrix. Send it an element (from the radio buttons in shiny), and it creates the matrix with just that element in it.
        Perhaps though, what I need to do, is have this also work for both adj matrix and bond matrix.
        """
        if elementToSave is None or elementToSave == "All":
            return #if we're saving all, or if the elemtn to save ie none from the radio button, return the matrix
        if matrixIn is None or matrixIn == []:
            print("element save matrix shiny, matrixIn is null")
            return

        if type(elementToSave) is not str:
            print("need to specify element as a string")
            return
        
        positionsToRemoveList = [] #positions in the lists to remove

        for i in range(1, len(matrixIn[0])):
            if(matrixIn[0][i][0]) != elementToSave:
                positionsToRemoveList.append(i)

        tempMatrix = []
        for i in matrixIn:
            tempLis = []
            if i[0][0] == '-' or i[0][0] == elementToSave:
                tempLis = [None for x in range(len(i))]
                for j in range(len(i)):
                    tempLis[j] = i[j]

                for j in range(len(tempLis))[::-1]:
                    if j in positionsToRemoveList:
                        tempLis.pop(j)
                tempMatrix.append(tempLis)

        return tempMatrix


    def genDistBondMatrix(self, verb = None): ##### maybe delete?
        """
        self.bondMatrixDist = []
        """
        if self.bondMatrixHeader is None or self.bondMatrixHeader == []:
            print(f"Bond Matrix is empty. {self.bondMatrixHeader}. Please run getBondMatrix() to populate bond matrix, and try again. \n"
                  +"Example useage: \n"
                  +"$ <PDB>.seqDict[""<Lipid of interest>""].getBondMatrix() \n"
                  +"$ <PDB>.seqDict[""<Lipid of interest>""].genDistBondMatrix()")
            return
        
        if verb == None:
            verb = self.verbose
        
        self.bondMatrixDist = [[None for x in range(len(self.bondMatrixHeader))] for y in range(len(self.bondMatrixHeader))]
        
        for i in range(len(self.bondMatrixHeader)):
            for j in range(len(self.bondMatrixHeader[i])):
                self.bondMatrixDist[i][j] = self.bondMatrixHeader[i][j]
        
        for i in range(len(self.bondMatrixDist)):
            for j in range(len(self.bondMatrixDist[i])):
                if self.bondMatrixDist[i][j] is None:
                    if i == j:
                        self.bondMatrixDist[i][j] = "XQ"
                    else:
                        self.bondMatrixDist[i][j] = "-"
                elif self.bondMatrixDist[i][j] is not None:
                    if self.bondMatrixDist[i][j] == "X":
                        self.bondMatrixDist[i][j] = "X"
                    else:
                        try:
                            if not self.bondMatrixDist[i][j].bonded:
                                self.bondMatrixDist[i][j] = "nb-"+str(f"{self.bondMatrixDist[i][j].bondType[:2]}").upper()+"[" + str(f"{self.bondMatrixDist[i][j].distAB:.5}") + "]"
                            else:
                                self.bondMatrixDist[i][j] = "[" + str(f"{self.bondMatrixDist[i][j].distAB:.5}") + "]"
                        except AttributeError:
                            self.bondMatrixDist[i][j] = str(self.bondMatrixDist[i][j])
        verbose_print(f"post fix, testBondMatrix: \n", v = verb)
        verbose_print("******************************************", v = verb)

        self.printBondMatrixVersionTwo(self.bondMatrixDist)


    def collectBondLengths(self):
        """Generate dictionary with all of the bond lengths for histogram purposes
        
        
        Saving C-C bonds. C-O bonds. C-H bonds. N-H bonds. N-C bonds
        steps:
            1. for the lipid, go through and look at each atom.
            2. for the atom, look at each clean bond and get the 'bond category' -> H-H, C-N, etc
            3. check: does this bond category exist? i.e., in the dictionary, is there the bond category we're looking at?
                3.1: 
                3.2: look at the opposite. 
            4. check for the opposite bond. if it exists, do not add.
        
        """
        
        bondDictionary = {}
        
        for atom in self.atoms:
            for cbond in atom.cleanBonds:
                
                bondName = cbond.atomA.element + '-' + cbond.atomB.element
                oppositeName = cbond.atomB.element + '-' + cbond.atomA.element
                oppositeBond = Bond(cbond.atomB, cbond.atomA, self.verbose)
                
                if bondName not in bondDictionary and oppositeName not in bondDictionary:
                    bondDictionary.setdefault(bondName, []).append(cbond)
                
                elif bondName in bondDictionary and oppositeName not in bondDictionary:
                    #check if the bond is already in the dictionary. If it is, skip, if not, add it.
                    if cbond in bondDictionary[bondName]:
                        continue
                    else: 
                        bondDictionary.setdefault(bondName, []).append(cbond)
                
                elif bondName not in bondDictionary and oppositeName in bondDictionary:
                    #check if the opposite bond is in the dictionary. If it is, skip. If not, add oppositeBond to the dictionary.
                    if oppositeBond in bondDictionary[oppositeName]:
                        continue
                    else:
                        bondDictionary.setdefault(oppositeName, []).append(oppositeBond) #here's the change. Add the oppositeBond to the oppositeName if bondName doesn't exist.
                
                elif bondName in bondDictionary and oppositeName in bondDictionary:
                    #check opposite name. If the opposite bond isn't in there, then add. If it is, skip.
                    if oppositeBond in bondDictionary[oppositeName]:
                        continue
                    else:
                        bondDictionary.setdefault(bondName, []).append(cbond)
                        
        return bondDictionary


    def bondListsString(self, bondDictionary = None):
        """
        Take the bond dictionary, and turn it into a csv style string to go to Shiny.
        bondDictionary: {'C-C': [<bond: X>, <bond: Y>], 'C-H': [<bond: A>, <bond: B>]}
        Go to -> single, 1.504, CC, double, 1.39, CC
        """

        bondList = []
        if bondDictionary == None:
            bondDictionary = self.collectBondLengths()

        for key, value in bondDictionary.items():
            for bnd in value:
                bndListRow = [bnd.bondType, bnd.distAB, bnd.bondSymbol]
                bondList.append(bndListRow)
        
        bondListString = ""

        for i in range(len(bondList)):
            for j in range(len(bondList[i])):
                bondListString += str(bondList[i][j])

                if j < len(bondList[i])-1:
                    bondListString += ","
            if i < len(bondList)-1:
                bondListString += "\n"

        return bondListString


    def lipBondListsStringShiny(self, bondListString = None):
        """
        
        """

        if bondListString == None:
            bondListString = self.bondListsString()

        newStr = "newType,Dist,bondAtoms2\n"
        newStr += bondListString

        return newStr


    def bondLengthsForDownload(self, bondDictionary = None):
        """
        Decided to make a function that would enable us to download all of the bond lengths as a csv.
        Bond (atoma.atomaserial - atomb.atombserial), bondtype, bondorder, bondlength, bondsymbol, error_detected
        
        """
        if bondDictionary == None:
            bondDictionary = self.collectBondLengths()

        titleString = "bond,bondType,bondOrder,bondLength,bondSymbol,errorDetected\n"

        bondList = []
        
        for key, value in bondDictionary.items():
            for bnd in value:
                bndName = bnd.atomA.name + '.' + str(bnd.atomA.serial) + '-' + bnd.atomB.name + '.' + str(bnd.atomB.serial)
                bndListRow = [bndName, bnd.bondType, bnd.bondOrder, bnd.distAB, bnd.bondSymbol, bnd.error]
                bondList.append(bndListRow)
        
        bondListString = ""
        bondListString += titleString

        for i in range(len(bondList)):
            for j in range(len(bondList[i])):
                bondListString += str(bondList[i][j])
        
                if j < len(bondList[i])-1:
                    bondListString += ","
            if i < len(bondList)-1:
                bondListString += "\n"

        return bondListString


    def setCentroid(self):
        """set the centroid of the lipid
        
        goal is to generate a value that would represent the center of the lipid.
        There are a few methods to do this. According to answer by Chris in 
        https://stackoverflow.com/questions/77936/whats-the-best-way-to-calculate-a-3d-or-n-d-centroid
        
        Three ways. Center = average(x), average(y), average(z)
        
        but also:
        Middle = mid(x), mid(y), mid(z)
        Median = med(x), med(y), med(z)
        
        So: center, get the average of all the X/Y/Z coords, and then you have the center. Although this can be distorted due to distribution of points.
        Middle: middle of the global bounding box. i.e., mean of the extrema.
        median: element in the middle of each dimension.
        
        Middle: problem with this that I forsee is that the question of how to determine the extremes. Perhaps what we do is find the min XYZ, max XYZ then find the mean of each
        
        center: take average of X, average of Y, average of Z.
        Middle: mean of max/min xyz
        median: take median of x,y,z
        
        """

        xCoords = []
        yCoords = []
        zCoords = []
        
        
        #make the lists of xyz coordinates
        for atom in self.atoms:
            xCoords.append(atom.x)
            yCoords.append(atom.y)
            zCoords.append(atom.z)
        
        # sort the coordinates
        xCoords.sort()
        yCoords.sort()
        zCoords.sort()
        
        #find the maximum, minimum, middle, median, and average values
        maximumX = max(xCoords)
        minimumX = min(xCoords)
        middleX = (maximumX + minimumX)/2
        medianX = statistics.median(xCoords)
        meanX = statistics.mean(xCoords)
        
        maximumY = max(yCoords)
        minimumY = min(yCoords)
        middleY = (maximumY + minimumY)/2
        medianY = statistics.median(yCoords)
        meanY = statistics.mean(yCoords)
        
        maximumZ = max(zCoords)
        minimumZ = min(zCoords)
        middleZ = (maximumZ + minimumZ)/2
        medianZ = statistics.median(zCoords)
        meanZ = statistics.mean(zCoords)
        
        self.centerXYZ = [meanX, meanY, meanZ]
        self.middleXYZ = [middleX, middleY, middleZ]
        self.medianXYZ = [medianX, medianY, medianZ]


    def getLipidCenter(self):
        return self.centerXYZ


    def makeListOfBonds(self):
        """

        idea: make a list of all of the bonds in the lipid
        """

        for atm in self.atoms:
            for bnd in atm.cleanBonds:
                bondFound = False
                if len(self.cleanBondLipidList) == 0:
                    self.cleanBondLipidList.append(bnd)
                    continue

                for x in self.cleanBondLipidList:
                    if x == bnd:
                        bondFound = True
                        continue
                    elif x.checkOppositeBond(bnd):
                        bondFound = True
                        continue
                if not bondFound: #if bondFound == False
                    self.cleanBondLipidList.append(bnd)


    def getResonanceBonds(self):
        """
        populate the self.resBondList (after running makeListOfBonds). For each of the bonds in the cleanBondLipidList that has a bond order of 1.5, add it to resBondList.
        Note: making resBondList the same as tBondList or cBondList, they will be a list of tuples. Tuple: (bondPos, atomA, atomB)

        """

        if self.cleanBondLipidList == []:
            self.makeListOfBonds()

        for bnd in self.cleanBondLipidList:
            if bnd.bondOrder == 1.5:
                resTuple = (bnd.bondPos, bnd.atomA, bnd.atomB)
                self.resBondList.append(resTuple)


    def getCisBondsSeleForNGLShiny(self):
        """
        goal: get the cis bonds in either a list or a string. Probably go with a string just to make it easy tbh.

        So, the idea is, from cbond list (tuple with the string name of the bonds, then atom 1 and atom 2.), make a list of the atoms in the list.
        go through the lipid's atoms. If the atom is in the cbond list tuple, save the index.
        So now we have an index list. Either return this and do the rest in r, or, turn it into this:

        '@X,Y,Z,A,B,C'
        

        """

        # make a list of atoms in cis bonds
        atomsInCis = []

        for tup in self.cBondList:
            atomsInCis.append(tup[1]) #tup[1] is atom1 in cis
            atomsInCis.append(tup[2]) #tup[2] is atom2 in cis

        #turn the list of atoms in cis into a list of indices of these bonds
        cisBondIndices = []
        for index, item in enumerate(self.atoms):
            if item in atomsInCis:
                cisBondIndices.append(index)

        return self.bondListToStrShiny(cisBondIndices)


    def getTransBondsSeleForNGLShiny(self): 
        """
        goal: get the trans bonds in either a list or a string. Probably go with a string just to make it easy tbh.

        So, the idea is, from tbond list (tuple with the string name of the bonds, then atom 1 and atom 2.), make a list of the atoms in the list.
        go through the lipid's atoms. If the atom is in the cbond list tuple, save the index.
        So now we have an index list. Either return this and do the rest in r, or, turn it into this:

        '@X,Y,Z,A,B,C'
        

        """

        # make a list of atoms in trans bonds
        atomsInTrans = []

        for tup in self.tBondList:
            atomsInTrans.append(tup[1]) #tup[1] is atom1 in cis
            atomsInTrans.append(tup[2]) #tup[2] is atom2 in cis

        #turn the list of atoms in trans into a list of indices of these bonds
        transBondIndices = []
        for index, item in enumerate(self.atoms):
            if item in atomsInTrans:
                transBondIndices.append(index)

        return self.bondListToStrShiny(transBondIndices)


    def getResonanceBondsSeleForNGLShiny(self):
        """
        goal: get the resonance bonds into a string for Shiny.

        from the res bond list (tuple with string name of the bonds, atom 1 and atom 2) make a list of the atoms int he list.
        Go through the atoms in the lipid. If it is in the resBondList/tuple, safe the index. When we have the index list,
        send it to bondListToStrShiny.
        

        resBondList
        [('C135976-O13A5977',  <Atom C135976 in PLPS34, MEMB>,  <Atom O13A5977 in PLPS34, MEMB>),
         ('C135976-O13B5978',  <Atom C135976 in PLPS34, MEMB>,  <Atom O13B5978 in PLPS34, MEMB>),
         ('P5982-O135983',  <Atom P5982 in PLPS34, MEMB>,  <Atom O135983 in PLPS34, MEMB>),
         ('P5982-O145984',  <Atom P5982 in PLPS34, MEMB>,  <Atom O145984 in PLPS34, MEMB>),
         ('C215993-O225994',  <Atom C215993 in PLPS34, MEMB>,  <Atom O225994 in PLPS34, MEMB>)]
        
        """

        #make a list of atoms in res bonds
        atomsInRes = []

        for tup in self.resBondList:
            atomsInRes.append(tup[1]) #tup[1] is atom1 in res
            atomsInRes.append(tup[2]) #tup[2] is atom2 in res

        #turn the list of atoms in res bonds into a list of indices of these bonds
        resBondIndices = []
        for index, item in enumerate(self.atoms):
            if item in atomsInRes:
                resBondIndices.append(index)

        return self.bondListToStrShiny(resBondIndices)


    def getErrorsSeleForNGLShiny(self):
        """
        goal: get the errors in either a list or a string. Probably go with a string just to make it easy tbh.

        So, the idea is, from bondErrorList (tuple with: element, atom.name, atom.serial, atom.numBond, error string), make a list of the atom names in the list.
        go through the lipid's atoms. If the atom is in the bondError list tuple, save the index.
        So now we have an index list. Send this to bondListToStrShiny() and return as:

        '@X,Y,Z,A,B,C'
        
        """

        # Error Tuple, element, atom.name, atom.serial, atom.numbond, error string.
        
        atomNamesWithErrors = []

        for tup in self.bondErrorList:
            atomNamesWithErrors.append(tup[1]) #atom.name is in tup[1]

        #turn the list of atoms in cis into a list of indices of these bonds
        errorIndex = []
        for index, item in enumerate(self.atoms):
            if item.name in atomNamesWithErrors:
                errorIndex.append(index)

        return self.bondListToStrShiny(errorIndex)


    def bondListToStrShiny(self, bList):
        """
        very simple method, take the bond list - list of atoms in cis, list of atoms in trans, list of resonance( to come??), list of errors, and return "@X,Y,Z" to be used in NGLVieweR

        note: bList should be a list of numbers - indices of the atoms in the lipid
        
        """

        lipStr = "@"
        #if bList is empty, return @ so nothing gets coloured
        if len(bList) <= 0:
            return lipStr

        #if bList is 1, return @X. Unless the number is negative.
        if len(bList) == 1:
            if bList[0] >= 0:
                lipStr += str(bList[0])
            return lipStr

        # make the rest of the numbers. number then comma. remove the last comma.
        for num in bList:
            if num >= 0:
                lipStr += str(num) + "," #need to add the number as a string

        #return the string minus the last character, which is the last ',' in the string
        return lipStr[:-1]


    def cisTransBondSummary(self, bondTuple):
        """
        take in a bond tuple, which is either cBondList or tBondList. pull out the unique bonds (eg: if we have C1-C2, and C2-C1 as bonds, only keep one of them), and return a list of lists of these trimmed bonds - [[atom1, atom2],[atom3,atom4]]
        """

        newOrderList = []

        for tup in bondTuple:
            atmOrder = []

            if tup[1].name <= tup[2].name:
                atmOrder.append(tup[1])
                atmOrder.append(tup[2])
            else:
                atmOrder.append(tup[2])
                atmOrder.append(tup[1])

            if atmOrder in newOrderList:
                continue
            else:
                newOrderList.append(atmOrder)

        return newOrderList


    def lipidSummaryShiny(self):
        """
        Make the text for the summary page for Lipids, in shiny.

        Output to be like this:
        
            Printing Lipid Summary:
            Lipid: POPS3
            Lipid contains 1 cis bond(s)
            -cis bonds found at positions: C14-C15
            Lipid contains 1 trans bond(s)
            -trans bonds found at positions: C24-C25
            Lipid contains 1 error(s)
            -errors found at positions: P1
 
        """

        cisSumList = self.cisTransBondSummary(self.cBondList)
        transSumList = self.cisTransBondSummary(self.tBondList)
        errorList = self.bondErrorList

        
        #get the string cis list
        strCisTest = ""
        for cis in cisSumList:
            strCisTest += str(cis[0].name) + "-" + str(cis[1].name) + ", "

        strCisSum = strCisTest[:-2]

        #get the string trans list
        strTransTest = ""
        
        for trans in transSumList:
            strTransTest += str(trans[0].name) + "-" + str(trans[1].name) + ", "

        strTransSum = strTransTest[:-2]

        #get the string error list
        strErrTest = ""

        for err in errorList:
            strErrTest += str(err[1]) + ", "

        strErrSum = strErrTest[:-2]

        #construct the summary string
        lipSummary = "<h2>Printing Lipid Summary: </h2> \n"
        lipSummary += "Lipid: " + self.lipidID + "<br> \n"

        if len(cisSumList) <= 0:
            lipSummary += "Lipid contains no cis carbon-carbon double bonds <br> \n"
        else:
            lipSummary += "Lipid contains " + str(len(cisSumList)) + " cis bond(s) <br> \n"
            lipSummary += "-cis bond(s) found between carbons: " + strCisSum + "<br> \n"

        if len(transSumList) <= 0:
            lipSummary += "Lipid contains no trans carbon-carbon double bonds <br> \n"
        else:
            lipSummary += "Lipid contains " + str(len(transSumList)) + " trans bond(s) <br> \n"
            lipSummary += "-trans bond(s) found between carbons: " + strTransSum + " <br> \n"
        
        if len(errorList) <= 0:
            lipSummary += "Lipid contains no structure errors <br> \n"
        else:
            lipSummary += "Lipid contains " + str(len(errorList)) + " error(s) <br> \n"
            lipSummary += "-errors found at position(s): " + strErrSum + " <br> \n"
        
        return lipSummary


    def findCCCCDihedral(self, atm): #find dihedral but this time, takes in 1 atom
        """
        idea here, is at the C==C bonds, we have something like:
    
            cis                trans
        H1         H2       H1        C3
         |        |          |       |
          C1 = = C2          C1 = = C2
         |        |          |       |
        C0         C3       C0       H2
    
        looking at the dihedral angle C-C=C-C for the torsion. 
        First take in an atom (C1 in this case. First of the double bond). Look for the single bonded carbon C1, C0. Save C0 and C1.
        Find C2. On C2, look for C3. check the dihedral angle for the carbons.

        17/03/2025: issue came up with vinyl ether. What happens if C0 is actually an Oxygen (as would happen in the vinyl ether bond)
        C-O-CH=CH-C-R
        This results in singleCounter being 0, and thus errors occurring.
        
        """
        
    
        doubleCounter = 0 #count how many carbons are attached.
        singleCounter = 0
        atm1 = atm
    
        # Find the previous atom in the chain. Atom 1 is the first atom in the C=C, so atom 0 is the carbon before this one.
        for bnd in atm.cleanBonds:
            if bnd.bondType == "single": #specifically looking for a single bond; the double bonded carbon is Atom 2. And if there are 2 double bonded carbons, it's an error/not a cis/trans bond
                if bnd.atomB.element == "H":
                    # Continue to next atom, because this method is not looking for the H-C bond
                    continue
                elif bnd.atomB.element == "C":
                    temp_single_atm = bnd.atomB #save this atom as the temporary single atom bond
                    singleCounter += 1
                elif bnd.atomB.element == "O":
                    # Vinyl ether bonds, could also be singly bonded to an Oxygen
                    temp_single_atm = bnd.atomB
                    singleCounter += 1
            elif bnd.bondType == "double":
                if bnd.atomB.element == "C":
                    temp_double_atm = bnd.atomB
                    doubleCounter += 1

        # have collected the carbon/oxygen atoms bonded to this C=C. Move onto determining structure

        if doubleCounter > 1:
            # shouldn't have more than one double bond, so it's a structural error.
            # NOTE: in some cases, in rings, specifically, this is called. However, in rings it should be closer to two resonance bond, or a single bond + double bond, so still an error, technically.

            logging.error(f"More than one double-bonded Carbon on atom {atm.name}, bond order {atm.totalBondOrder}, with {atm.numBonds} bonds. Dihedral angle cannot be calculated at this time.")            
            dihedError = ("C", atm.name, atm.serial, atm.numBonds, f"Dihedral angle calculation failed. Carbon {atm.name} had 2 double bonds, with bond order of {atm.totalBondOrder}.")
            self.bondErrorList.append(dihedError)
            return
        
        if singleCounter == 1:
            atm0 = temp_single_atm # either the oxygen or carbon is the single bond
        elif singleCounter > 1:
            # Not expecting more than one single bonded heavy atom when calculating cis/trans bonds. Exiting.
            logging.error(f"More than one single bonded heavy atom conjugated to {atm.name} in a double bond. check structure")
            return
        elif singleCounter < 1:
            # Carbon has the double bond, and then no other heavy atoms, implying multiple hydrogens. So this is likely the end of a chain, so not a cis/trans bond
            logging.warning(f"Carbon carbon double bond seems to be at the end of the chain. No cis/trans assignment possible for {atm.name}.")
            return
   
        if doubleCounter == 1:
            atm2 = temp_double_atm
    
        singleCounter = 0

        # Find the last carbon in the chain
        
        for bnd in atm2.cleanBonds:
            if bnd.atomB == atm1: #preventing recursive loops
                continue
            if bnd.atomB.element == "C":
                if bnd.bondType == "double": #atm2 has a second double bond? issue here, quit out. This will throw an error later.
                    return
                if bnd.bondType == "single":
                    temp_single_atm = bnd.atomB
                    singleCounter += 1
            elif bnd.atomB.element == "H":
                continue
            else:
                if bnd.bondType == "double":
                    return
                elif bnd.bondType == "single": #not a carbon or hydrogen bond
                    temp_single_atm = bnd.atomB
                    singleCounter += 1

        if singleCounter == 1:
            atm3 = temp_single_atm
        elif singleCounter > 1:
            return

        # make Points for each of the atoms in the chain
        C0 = Point(atm0.x, atm0.y, atm0.z)
        C1 = Point(atm1.x, atm1.y, atm1.z)
        C2 = Point(atm2.x, atm2.y, atm2.z)
        C3 = Point(atm3.x, atm3.y, atm3.z)

        # calculate the dihedral angle
        angle = utility.dihedral_Point(C0, C1, C2, C3)
        rotName = utility.rotamerName(angle)
        
        return angle, rotName


    def findHCCHDihedral(self, atm): #find dihedral but this time, takes in 1 atom
        """
        idea here, is at the C==C bonds, we have something like:
    
            cis                trans
        H1         H2       H1        C3
         |        |          |       |
          C1 = = C2          C1 = = C2
         |        |          |       |
        C0         C3       C0       H2
    
        looking at the dihedral angle H-C=C-H for the torsion. Ideally, this should be similar to the C-C-C-C dihedral.
        First take in an atom (C1 in this case. First of the double bond). Look for the hydrogen on C1, H1. if there are 0 or >1 hydrogens, throw error. Save H1.
        Find C2. On C2, look for H2. Again, if there are 0 hydrogens, or more than  1 hydrogen, throw error.
        
        
        """

        doubleCounter = 0 #count how many carbons are attached.
        hydrogenCounter = 0
        atmC1 = atm
    
        for bnd in atm.cleanBonds:
            if bnd.atomB.element == "H":
                if bnd.bondType == "single": #note, should always be single, hydrogen shouldn't be anything but.
                    temp_hydrogen_atm = bnd.atomB
                    hydrogenCounter += 1
            elif bnd.atomB.element == "C":
                if bnd.bondType == "double":
                    temp_double_atm = bnd.atomB
                    doubleCounter += 1
                elif bnd.bondType == "single":
                    continue
    
        if hydrogenCounter == 1:
            atmH1 = temp_hydrogen_atm
        elif hydrogenCounter < 1:
            print("error: no hydrogens found!")
            return
        elif hydrogenCounter > 1:
            print("error: more than one hydrogen found. Either structure error or cis/trans irrelevant")
            return
    
        if doubleCounter == 1:
            atmC2 = temp_double_atm
        elif doubleCounter < 1:
            print("error: no double bond found. error")
            return
        elif doubleCounter > 2:
            print("error: multiple double bonds found. error")
            return
    
        hydrogenCounter = 0
        
        for bnd in atmC2.cleanBonds:
            if bnd.atomB == atmC1:
                continue
            if bnd.atomB.element == "H":
                if bnd.bondType == "single": #should be single
                    temp_hydrogen_atm = bnd.atomB
                    hydrogenCounter += 1
            elif bnd.atomB.element == "C":
                if bnd.bondType == "single":
                    continue
                elif bnd.bondType == "double":
                    logging.error(f"Second carbon=carbon double found in dihedral angle calculation. Check structure. {bnd.atomA} = {bnd.atomB}.")
                    return

        if hydrogenCounter == 1:
            atmH2 = temp_hydrogen_atm
        elif hydrogenCounter < 1:
            print("error: no hydrogens found!")
            return
        elif hydrogenCounter > 1:
            print("error: too many hydrogens found. check structure")
            return
    
        H1 = Point(atmH1.x, atmH1.y, atmH1.z)
        C1 = Point(atmC1.x, atmC1.y, atmC1.z)
        C2 = Point(atmC2.x, atmC2.y, atmC2.z)
        H2 = Point(atmH2.x, atmH2.y, atmH2.z)
    
        angle = utility.dihedral_Point(H1, C1, C2, H2)
        rotName = utility.rotamerName(angle)
    
        return angle, rotName


    def checkDihedrals(self, atm):
        """
        Since typing the other method was taking too long:
        this is a method to call where it will calculate the dihedrals around carbon-carbon double bonds. 

        CCCC and HCCH
        """

        try:
            CCCCang, CCCCrotName = self.findCCCCDihedral(atm) #NOTE: in cases where it's not a simple C=C with hydrogens, need a way of addressing this. Returning standard? throwing errors? etc
            HCCHang, HCCHrotName = self.findHCCHDihedral(atm)
        except TypeError:
            logger.error("TypeError found in checkDihedrals. Setting angle names to 'NA'")
            CCCCrotName = "NA"
            HCCHrotName = "NA"

        return CCCCrotName, HCCHrotName


    def setLipidSummaryCSV(self):
        """
        2025/9/26
        After showing the online version to Mira, she suggested modifying/adding/changing the download of the lipid summary in Shiny to be downloaded as a csv.
        So, thinking of how to do this.
        Doing it the way I have in the past:
        make a long string as a csv type feature. Then send that to shiny to read in and turn it to a dataframe. Then print as a csv.

        This function is the first step, getting and putting that information for each individual lipid.
        want to have: lipid name, number of cis, trans, res bonds, number of errors. anything else?

                self.lipidSummaryCSV = ""

        [[<Atom C210.65 in DUPC1, MEMB>, <Atom C29.63 in DUPC1, MEMB>], [<Atom C212.70 in DUPC1, MEMB>, <Atom C213.72 in DUPC1, MEMB>], [<Atom C310.110 in DUPC1, MEMB>, <Atom C39.108 in DUPC1, MEMB>], [<Atom C312.115 in DUPC1, MEMB>, <Atom C313.117 in DUPC1, MEMB>]]


        
        """

        self.lipidSummaryCSVString = ""
        self.lipidSummaryCSVString += self.lipidID + "," + str(len(self.cBondList)) + "," + str(len(self.tBondList)) + "," + str(len(self.resBondList)) + "," + str(len(self.bondErrorList)) + "\n"

        ##### end lipidSummaryCSV function ####
############ END LIPID CLASS/OBJECT ############



class Bond:
    def __init__(self, atomA, atomB, v = 'true'):
        self.atomA = atomA
        self.atomB = atomB
        self.verbose = v
        self.distAB = self.calcDist()
        self.bondType = None   #what type of bond? single, double? if double, cis/trans? can we determine this? long, short. self. If bond is too long/short or this is atom bonded to itself
        self.name = self.getName()
        self.bondPos = self.getBondPos()
        self.bonded = self.isBond()
        self.bondOrder = 0.0
        self.bondSymbol = None
        self.setBondSymbol()
        self.setOrder()
        self.error = False


    def __str__(self):
        return f"Bond: [{self.atomA.name}.{str(self.atomA.serial)}-{self.atomB.name}.{str(self.atomB.serial)}]"


    def __repr__(self):
        return f"<Bond: [{self.atomA.name}.{str(self.atomA.serial)}-{self.atomB.name}.{str(self.atomB.serial)}]>"


    def __eq__(self, otherBond):
        if not isinstance(otherBond, Bond):
            return NotImplemented
        return self.atomA == otherBond.atomA and self.atomB == otherBond.atomB


    def checkOppositeBond(self, otherBond):
        """
        
        """
        return self.atomA == otherBond.atomB and self.atomB == otherBond.atomA


    def calcDist(self):
        """ Calculate the distance between two atoms
        """
        
        xDifSq = (self.atomB.x - self.atomA.x)**2
        yDifSq = (self.atomB.y - self.atomA.y)**2
        zDifSq = (self.atomB.z - self.atomA.z)**2

        return math.sqrt(xDifSq + yDifSq + zDifSq)


    def getName(self):
        name = ("bond between: " + str(self.atomA.name) + str(self.atomA.serial) +
                " and " + str(self.atomB.name) + str(self.atomB.serial))
        
        return name


    def getBondPos(self):
        position = (self.atomA.name + str(self.atomA.serial) + "-" + 
                   self.atomB.name + str(self.atomB.serial))
        return position


    def isBond(self):
        """Function determines if this bond represents a real bond or not.
        
        The bond or not bond is determined by the distance between the atoms. 
        
        Element 1	Element 2	Typical bond length (Å)	Remarks
        
        C	C	1.44	C-C single shortened; range 1.421-1.46
        C	C	1.39	C-C aromatic or near two triple bonds; range 1.373-1.395
        C	C	1.34	C-C double or partial triple; range 1.309-1.337
        C	C	1.20	C-C triple; range 1.204-1.206

        C	N	1.48	C-N single; range 1.472-1.479
        C	N	1.43	C-N aromatic
        C	N	1.34	C-N partial double; range 1.322-1.352
        C	N	1.16	C-N triple

        C	O	1.47	C-O single strained
        C	O	1.36	C-O partial double
        C	O	1.24	C-O double; range 1.23-1.26
        C	O	1.19	C-O shortened double; range 1.17-1.207

        
        the question: how do we determine if it's a bond or not? For now, I'm going to go with a distance table.
        http://www.csb.yale.edu/userguides/datamanip/uppsala/manuals.20020128/typical_bonds.html
        this has a listof bond lengths, derived from Handbook of Chemsitry and Physics.
        distances are in Angstroms (Å)
        C-H single: 1.09 (1.056-1.115)
        C-C single: 1.53 (1.49-1.54)
        C-C double: 1.34 (1.309-1.337)
        C-N single: 1.48 (1.472-1.479)
        C-O single: 1.43
        # C-O double: 1.24 (1.23-1.26)
        # C-P single: 1.87
        # N-H single: 1.01
        # O-H single: 0.98
        # P-H single: 1.42
        # O-N single: 1.46
        # O-N double: 1.14
        # O-P single: 1.63
        # O-P double: 1.38
        # elements: C, H, N, O, P
        
        second note: when it's time to optimize (once logic is done/speed everything up), there are goinn to be duplicates: eg
        C-H bond is the same as H-C bond. so can clean those up. Maybe atomAElement/BElement can be swapped. Like, if A is H, swap with
        B unless also H. Set an order. if A is < B (so not in alphabetial order), swap. (not including hydrogens). Maybe.
       
        2024-08-13 update:
        New values for these numbers. 
        C-C: single bond >= 1.4, double bond <1.4
        With big membrane dataset, this leaves 23 bonds that should be single bonds (based on structure) as double bonds, and 7 double bonds (based on structure) as single bonds.
        This is an error of approximately 0.165% and 1.2%.
        
        C-N, 1.31 single to short.
        Looking at the current values, there are some structures which were considered short, but structure wise is a single bond. So, adjusting to make them all single bonds. So, > 1.31.
        On the other end, the long bonds we have were also okay, and should be single bonds. So, < 1.62 for single bonds.
        
        Oxygen-Phosphorus, new resonance < 1.5240 <= new single
        see oneNote for all the details, but in short: generated histogram of the lengths of the O-P bonds, and plotted the histogram and density charts. There was overlap. Saw where the density charts crossed - i.e, when the resonance dipped below the single bonds. found the bin that happened, and used that bin (roughly midpoint, but slightly off midpoint) to determine the position where resonance vs single changes. It's not perfect, so there will be some error moving forward. Hence the desire for structure plus bond distance determination for errors.
        
        Carbon-Oxygen:
        double < 1.2353 < resonance < 1.3051 < single
        
        Using similar analysis to oxygen-phosphorus, plotted all the distances with the groups that were determined by looking at the structure (i.e., if the structure would be a single bond, it's labelled as a single bond. Structure says double, it's labelled as a double, and if the structure is, or could be, a resonance double, then it's a resonance bond in this analysis), and plotting as a histogram with the densities overlayed. Where the density overlap changes (i.e., density of double goes below denisty of resonance, or density of resonance goes below density of single bonds), near the middle point of that bin is determined to be the cutoff). This version had more errors than in the above O-P, so we will see if these numbers need further adjusting.
        
        FUTURE UPDATE: for actual version 2 of the checker, I think a mixture of structure connectivity and bond lengths could be good. So something like an adjacency matrix/graph (which is just an adj matrix with more steps) for the connectivity, and compare that to a database we have. Then knowing what the matrix should be with the connectivity (eg: 1 = single, 2 = cis, 3 = trans, 4 = resonance) we can compare and see if it matches. If not, go into error checking.
        
        """

        atomAElement = str(self.atomA.element)
        atomBElement = str(self.atomB.element)

        if atomAElement == "":
            verbose_print("A element none", v = self.verbose) #can this happen anymore?
            return
        
        if atomAElement == 'C':
            if atomBElement == 'C':            # C-C bond 1.53(1.49-1.54)S, C-C bond 1.44(1.421-1.46) shortened single, C-C bond 1.39 (1.373-1.395) aromatic|near two triple bonds, 
                                               # C=C bond 1.34 (1.309-1.337)D/partial triple, C-=C bond 1.20(1.204-1.206) T
                return self.setCarbonCarbonBond()

            elif atomBElement == 'H':            # C-H bond 1.09(1.056-1.115)
                return self.setCarbonHydrogenBond()

            elif atomBElement == 'N':            # C-N bond 1.48(1.472-1.479)S, C-N bond 1.43 aromatic, C--N bond 1.34(1.322-1.352) partial double, C-=N bond 1.16T
                return self.setCarbonNitrogenBond()

            elif atomBElement == 'O':            # C-O bond 1.43S, C-O bond 1.47 S strained, C--O bond 1.36 partial double, C=O bond 1.24(1.23-1.26)D, C=O bond 1.19(1.17-1.207) shortened double
                return self.setCarbonOxygenBond()

            elif atomBElement == 'P':            # C-P bond 1.87S
                return self.setCarbonPhosphorusBond()

            elif atomBElement == 'XX':
                return self.setCarbonCarbonBond()

        elif atomAElement == 'H':
            if atomBElement == 'C':            # H-C bond 1.09(1.056-1.115)
                return self.setHydrogenCarbonBond()

            elif atomBElement == 'H':            # H-H bond. this shouldn't happen
                return self.setHydrogenHydrogenBond()
    
            elif atomBElement == 'N':            # H-N bond 1.01
                return self.setHydrogenNitrogenBond()
    
            elif atomBElement == 'O':            # H-O bond 0.98
                return self.setHydrogenOxygenBond()
    
            elif atomBElement == 'P':            # H-P bond 1.42
                return self.setHydrogenPhosphorusBond()

            elif atomBElement == 'XX':
                return self.setCarbonHydrogenBond()

        elif atomAElement == 'N':
            if atomBElement == 'C':            # N-C bond 1.48(1.472-1.479)S, N-C bond 1.43 aromatic, N=C bond 1.34(1.322-1.352) partial double, N-C bond 1.16T
                return self.setNitrogenCarbonBond()
                
            elif atomBElement == 'H':            # N-H bond 1.01
                return self.setNitrogenHydrogenBond()
                
            elif atomBElement == 'N':            # N-N bond TODO FIND DATA
                return self.setNitrogenNitrogenBond()
            
            elif atomBElement == 'O':            # N-O bond 1.46S, N=O bond 1.14D
                return self.setNitrogenOxygenBond()
            
            elif atomBElement == 'P':            # N-P bond TODO FIND DATA
                return self.setNitrogenPhosphorusBond()
                
            elif atomBElement == 'XX':
                return self.setCarbonNitrogenBond()
        
        elif atomAElement == 'O':
            if atomBElement == 'C':            # O-C bond 1.43-1.47 S.Single strained, O=C bond 1.36PartialDouble, 1.24(1.23-1.26)D, 1.19(1.17-1.207) shortened double
                return self.setOxygenCarbonBond()

            elif atomBElement == 'H':            # H-O bond 0.98 avg
                return self.setOxygenHydrogenBond()

            elif atomBElement == 'N':            # O-N bond 1.46S, O=N bond 1.14D
                return self.setOxygenNitrogenBond()
                
            elif atomBElement == 'O':            # check again but O=O, 1.21 A, H2O2 O-O bond 1.48A
                return self.setOxygenOxygenBond()

            elif atomBElement == 'P':            # O-P bond 1.63S, O=P bond 1.38D
                return self.setOxygenPhosphorusBond()

            elif atomBElement == 'XX':
                return self.setCarbonOxygenBond()

        elif atomAElement == 'P':
            if atomBElement == 'C':            # C-P bond 1.87 avg
                return self.setPhosphorusCarbonBond()
                    
            elif atomBElement == 'H':          # H-P bond 1.42 avg
                return self.setPhosphorusHydrogenBond()
                
            elif atomBElement == 'N':          # N-P bond ~1.591A
                return self.setPhosphorusNitrogenBond()
                
            elif atomBElement == 'O':          # O-P bond 1.63S, O=P bond 1.38D
                return self.setPhosphorusOxygenBond()
                
            elif atomBElement == 'P': #this shouldn't happen
                return self.setPhosphorusPhosphorusBond()

            elif atomBElement == 'XX':
                return self.setCarbonPhosphorusBond()

        elif atomAElement == "XX":  #NOTE: 25-06-2025: for now, going to treat XX as a carbon. See if this works without major rewrites.
            #print(f"AtomA is XX, AtomB is {atomBElement}")
            if atomBElement == 'C':
                return self.setCarbonCarbonBond() #
            elif atomBElement == 'H':
                return self.setCarbonHydrogenBond()
            elif atomBElement == 'N':
                return self.setCarbonNitrogenBond()
            elif atomBElement == 'O':
                return self.setCarbonOxygenBond()
            elif atomBElement == 'P':
                return self.setCarbonPhosphorusBond()
            elif atomBElement == 'XX':
                if self.distAB == 0.0:
                    self.bondType = "self"
                    return False
                elif self.distAB < 1.0:
                    self.bondType = "short"
                    return False
                elif self.distAB > 2.0:
                    self.bondType = "long"
                    return False
                else:
                    self.bondType = "single"
                    return True


    def setCarbonCarbonBond(self):
        """Carbon-Carbon bonds for bond assignment
        """
        
        if self.distAB >= 1.71:                         # 2024/08/14 update: changed to >= 1.71, and single to < 1.71. Big membrane distances go up to 1.71 for single bonds
            self.bondType = "long"
            return False
        elif self.distAB < 1.71 and self.distAB >= 1.4: # 2024/08/13 update: changed to >= 1.4. big membrane d
            self.bondType = "single"
            return True
        elif self.distAB < 1.4 and self.distAB >= 1.25: # 2024/08/13 update: changed to < 1.4 (not <1.39)
            self.bondType = "double"
            return True
        elif self.distAB < 1.25 and self.distAB >= 1.18:
            self.bondType = "triple"
            return True
        elif self.distAB < 1.18 and self.distAB > 0:
            self.bondType = "short"
            return False
        elif self.distAB == 0.0:
            self.bondType = "self"
            return False
        #### end setCarbon-Carbon bond ####


    def setCarbonHydrogenBond(self):
        """Carbon-Hydrogen bonds for bond assignment purposes
        """
        
        # C-H bond 1.09(1.056-1.115)
        if self.distAB >= 1.25:
            self.bondType = "long"
            return False
        elif self.distAB < 1.25 and self.distAB >= 0.8:
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:
            self.bondType = "short"
            return False
        ### end setCarbonHydrogenBond ###


    def setCarbonNitrogenBond(self):
        """Carbon-Nitrogen bonds for bond assignment purposes
        """
        
        # C-N bond 1.48(1.472-1.479)S, C-N bond 1.43 aromatic, C--N bond 1.34(1.322-1.352) partial double, C-=N bond 1.16T
        if self.distAB >= 1.62:                            # 2024/08/13 update changed to >= 1.62 from >1.6. This is due to the structures seeing single goes to 1.62 (in big membrane).
            self.bondType = "long"
            return False
        elif self.distAB < 1.62 and self.distAB >= 1.31:   # 2024/08/13 update: changed to < 1.62 , >= 1.31. from the histograms; single went down to 1.31 and up to 1.61
            self.bondType = "single"
            return True
        elif self.distAB < 1.31:                           # 2024/08/13 update: changed to < 1.31 to match the histograms
            self.bondType = "short"
            return False
        ### end setCarbonNitrogenBond ###


    def setCarbonOxygenBond(self):
        """Carbon-Oxygen bonds for bond assignment purposes
        """
        
        # C-O bond 1.43S, C-O bond 1.47 S strained, C--O bond 1.36 partial double, C=O bond 1.24(1.23-1.26)D, C=O bond 1.19(1.17-1.207) shortened double
        if self.distAB >= 1.55:                              # 2024/08/13 update: changed to >= 1.55 (from 1.5) due to the histogram from big membrane
            self.bondType = "long"
            return False
        elif self.distAB < 1.55 and self.distAB >= 1.3051:   # 2024/08/13 update: changed to < 1.55 and >= 1.3051 (from > 1.3 and < 1.5) based on the histogram data explained above.
            self.bondType = "single"
            return True
        elif self.distAB < 1.3051 and self.distAB >= 1.2353: # 2024/08/13 update: added this element, resonance bond. < 1.3051 and >= 1.2353
            self.bondType = "resonance"
            return True
        elif self.distAB < 1.2353 and self.distAB >= 1.14:   # 2024/08/13 update: changed from > 1.14 to >= 1.14, and < 1.29 to < 1.2353
            self.bondType = "double"
            return True
        elif self.distAB < 1.14:                             # 2024/08/13 update: changed from < 1.13 to < 1.14 (due to big membrane values)
            self.bondType = "short"
            return False
        ### end setCarbonOxygenBond ###


    def setCarbonPhosphorusBond(self):
        """Carbon-Phosphorus bonds for bond assignment purposes
        """
        
        # C-P bond 1.87S
        if self.distAB >= 2.2:                          # 2024/08/13 update: changed to >= 2.2 (from > 2.2)
            self.bondType = "long"
            return False
        elif self.distAB < 2.2 and self.distAB >= 1.4:  # 2024/08/13 update: changed to < 2.2 and >= 1.4 (from < 2.1 and > 1.4)
            self.bondType = "single"
            return True
        elif self.distAB < 1.4:                         # 2024/08/13 update: changed to < 1.4 (from <1.39)
            self.bondType = "short"
            return False
        ### end setCarbonPhosphorusBond ###


    def setHydrogenCarbonBond(self):
        """Hydrogen-Carbon bonds for bond assignment purposes
        """
        
        # H-C bond 1.09(1.056-1.115)
        if self.distAB >= 1.25:                               # 2024/08/13 update:  changed to >= 1.25
            self.bondType = "long"
            return False
        elif self.distAB < 1.25 and self.distAB >= 0.8:       # 2024/08/13 update: changed to < 1.25 (from < 1.24) and >= 0.8
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:                               # 2024/08/13 update: changed to < 0.8 from 0.79
            self.bondType = "short"
            return False
        ### end setHydrogenCarbonBond ###


    def setHydrogenHydrogenBond(self):
        """Hydrogen-Hydrogen bonds for bond assignment purposes
        """
                
        # H-H bond. this shouldn't happen
        if self.distAB == 0.0:
            self.bondType = "self"
            return False
        else:
            self.bondType = "self"
            return False
        ### end setHydrogenHydrogenBond ###


    def setHydrogenNitrogenBond(self):
        """Hydrogen-Nitrogen bonds for bond assignment purposes
        """
        
        # H-N bond 1.01
        if self.distAB >= 1.2:                               # 2024/08/13 update: changed to >= 1.2 from > 1.2
            self.bondType = "long"
            return False
        elif self.distAB < 1.2 and self.distAB >= 0.8:       # 2024/08/13 update: changed from < 1.19 and > 0.8 to < 1.2 and >= 0.8
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:                              # 2024/08/13 update: change dfrom < 0.79 to < 0.8
            self.bondType = "short"
            return False
        ### end setHydrogenNitrogenBond ###


    def setHydrogenOxygenBond(self):
        """Hydrogen-Oxygen bonds for bond assignment purposes
        """
        
        # H-O bond 0.98
        if self.distAB >= 1.2:                               # 2024/08/13 update: changed to >= 1.2 from > 1.2
            self.bondType = "long"
            return False
        elif self.distAB < 1.2 and self.distAB >= 0.8:       # 2024/08/13 update: changed to < 1.2 and >= 0.8 from > 0.8 and < 1.19
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:                              # 2024/08/13 update: changed to < 0.8 from < 0.79
            self.bondType = "short"
            return False
        ### end setHydrogenOxygenBond ###


    def setHydrogenPhosphorusBond(self):
        """Hydrogen-Phosphorus bonds for bond assignment purposes
        """
        
        # H-P bond 1.42
        if self.distAB >= 1.6:                               # 2024/08/13 update: changed to >= 1.6 from > 1.6
            self.bondType = "long"
            return False
        elif self.distAB < 1.6 and self.distAB >= 1.2:       # 2024/08/13 update: changed from < 1.59 and > 1.2 to < 1.6 and >= 1.2
            self.bondType = "single"
            return True
        elif self.distAB < 1.2:                               # 2024/08/13 update: changed from < 1.19 to < 1.2
            self.bondType = "short"
            return False
        ### end setHydrogenPhosphorusBond ###


    def setNitrogenCarbonBond(self):
        """Nitrogen-Carbon bonds for bond assignment purposes
        """
        
        # N-C bond 1.48(1.472-1.479)S, N-C bond 1.43 aromatic, N=C bond 1.34(1.322-1.352) partial double, N-C bond 1.16T
        if self.distAB >= 1.62:                               # 2024/08/13 update: changed from > 1.6 to >= 1.62
            self.bondType = "long"
            return False
        elif self.distAB < 1.62 and self.distAB >= 1.31:      # 2024/08/13 update: changed from < 1.59 and > 1.4 to < 1.62 and >= 1.31
            self.bondType = "single"
            return True
        elif self.distAB < 1.31:                              # 2024/08/13 update: changed from < 1.39 to < 1.31
            self.bondType = "short"
            return False
        ### end setNitrogenCarbonBond ###


    def setNitrogenHydrogenBond(self):
        """Nitrogen-Hydrogen bonds for bond assignment purposes
        """
        
        # N-H bond 1.01
        if self.distAB >= 1.2:                                # 2024/08/13 update: changed from > 1.2 to >= 1.2
            self.bondType = "long"
            return False
        elif self.distAB < 1.2 and self.distAB >= 0.8:        # 2024/08/13 update: changed from < 1.19 and > 0.8 to < 1.2 and >= 0.8
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:                               # 2024/08/13 update: changed from < 0.79 to < 0.8
            self.bondType = "short"
            return False
        ### end setNitrogenHydrogenBond ###


    def setNitrogenNitrogenBond(self):
        """Nitrogen-Nitrogen bonds for bond assignment purposes
        """
        
        # N-N bond TODO FIND DATA
        if self.distAB == 0.0:
            self.bondType = "self"
            return False
        else:
            self.bondType = "self"
            return False
        ### end setNitrogenNitrogenBond ###


    def setNitrogenOxygenBond(self):
        """Nitrogen-Oxygen bonds for bond assignment purposes
        """
        
        # N-O bond 1.46S, N=O bond 1.14D
        if self.distAB >= 1.6:                            # 2024/08/13 update: change from  > 1.6 to >= 1.6
            self.bondType = "long"
            return False
        elif self.distAB < 1.6 and self.distAB >= 1.3:    # 2024/08/13 update: change > 1.3 to >= 1.3, and < 1.59 to < 1.6
            self.bondType = "single"
            return True
        elif self.distAB < 1.3 and self.distAB >= 0.8:    # 2024/08/13 update: change > 0.8 to >= 0.8 and < 1.29 to < 1.3
            self.bondType = "double"
            return True
        elif self.distAB < 0.8:                           # 2024/08/13 update: changed from < 0.79 to < 0.8
            self.bondType = "short"
            return False
        ### end setNitrogenOxygenBonds ###


    def setNitrogenPhosphorusBond(self):
        """Nitrogen-Phosphorus bonds for bond assignment purposes
        """
        
        verbose_print("N-P bond", self.distAB, v = self.verbose)   #is there a result for this?
        verbose_print("unlikely bond need data", v = self.verbose) #according to https://doi.org/10.1021/ja054467r, one of their experiments resulted in a structure with a P-N bond of "1.591A", which was described as "not unusual, being well in the range of reported bond lenghts for this unit".
        if self.distAB >= 1.8:                               # 2024/08/13 update: changed > 1.8 to >= 1.8
            self.bondType = "long"
            return False
        elif self.distAB < 1.8 and self.distAB >= 1.3:       # 2024/08/13 update: changed < 1.3 and > 1.79 to >= 1.3 and < 1.8 - for some reason the values were opposite?
            self.bondType = "single"
            return True
        elif self.distAB < 1.3:                              # 2024/08/13 update: changed < 1.29 to < 1.3
            self.bondType = "short"
            return False
        ### end setNitrogenPhosphorusBond ###


    def setOxygenCarbonBond(self):
        """Oxygen-Carbon bonds for bond assignment purposes
        """
        
        # O-C bond 1.43-1.47 S.Single strained, O=C bond 1.36PartialDouble, 1.24(1.23-1.26)D, 1.19(1.17-1.207) shortened double
        if self.distAB >= 1.55:                               # 2024/08/13 update: changed to >= 1.55 from > 1.5, due to histogram from big membrane
            self.bondType = "long"
            return False
        elif self.distAB < 1.55 and self.distAB >= 1.3051:    # 2024/08/13 update: changed to < 1.55 and >= 1.3051 from < 1.49 and > 1.3
            self.bondType = "single"
            return True
        elif self.distAB < 1.3051 and self.distAB >= 1.2353:  # 2024/08/13 update: added this element, resonance bond. < 1.3051 and >= 1.2353
            self.bondType = "resonance"
            return True
        elif self.distAB < 1.2353 and self.distAB >= 1.14:    # 2024/08/13 update: changed from > 1.14 to >= 1.14, and < 1.29 to < 1.2353
            self.bondType = "double"
            return True
        elif self.distAB < 1.14:                              # 2024/08/13 update: changed from < 1.13 to < 1.14 (due to big membrane values)
            self.bondType = "short"
            return False
        ### end setOxygenCarbonBond ###


    def setOxygenHydrogenBond(self):
        """Oxygen-Hydrogen bonds for bond assignment purposes
        """
        
        # H-O bond 0.98 avg
        if self.distAB >= 1.2:                                # 2024/08/13 update: changed from > 1.2 to >= 1.2
            self.bondType = "long"
            return False
        elif self.distAB < 1.2 and self.distAB >= 0.8:        # 2024/08/13 update: changed from > 0.8 and < 1.19 to >= 0.8 and < 1.2
            self.bondType = "single"
            return True
        elif self.distAB < 0.8:                               # 2024/08/13 update: changed from > 0.79 to < 0.8
            self.bondType = "short"
            return False
        ### end setOxygenHydrogenBond ###


    def setOxygenNitrogenBond(self):
        """Oxygen-Nitrogen bonds for bond assignment purposes
        """
        
        # O-N bond 1.46S, O=N bond 1.14D
        if self.distAB >= 1.6:                            # 2024/08/13 update: changed from > 1.6 to >= 1.6
            self.bondType = "long"
            return False
        elif self.distAB < 1.6 and self.distAB >= 1.3:    # 2024/08/13 update: changed from > 1.3 to >= 1.3, and < 1.59 to < 1.6
            self.bondType = "single"
            return True
        elif self.distAB < 1.3 and self.distAB >= 0.8:    # 2024/08/13 update: changed > 0.8 to >= 0.8, and < 1.29 to < 1.3
            self.bondType = "double"
            return True
        elif self.distAB < 0.8:                               # 2024/08/13 update: chantged < 0.79 to < 0.8
            self.bondType = "short"
            return False
        ### end setOxygenNitrogenBond ###


    def setOxygenOxygenBond(self):
        """Oxygen-Oxygen bonds for bond assignment purposes
        """
        
        # check again but O=O, 1.21 A, H2O2 O-O bond 1.48A
        if self.distAB >= 1.6:                               # 2024/08/13 update: changed from > 1.6 to >= 1.6
            self.bondType = "long"
            return False
        elif self.distAB < 1.6 and self.distAB >= 1.3:       # 2024/08/13 update: changed from < 1.59 to < 1.6, and > 1.3 to >= 1.3. Note: The literature value for the bond length of oxygen was 1.2075 angstroms (O2)
            self.bondType = "single"                         # In O2 the O−O bond length is 1.21
            return True
        elif self.distAB < 1.3 and self.distAB >= 1.1:       # In H2O2, the O-O bond length is 1.48 A             # 2024/08/13 update: changed < 1.29 to < 1.3 and > 1.1 to >= 1.1
            self.bondType = "double"
            return True
        elif self.distAB < 1.1 and self.distAB > 0:          # 2024/08/13 update: changed from < 1.0 to < 1.1
            self.bondType = "short"
            return False
        elif self.distAB == 0:
            self.bondType = "self"
            return False
        ### end setOxygenOxygenBond ###


    def setOxygenPhosphorusBond(self):
        """Oxygen-Phosphorus bonds for bond assignment purposes
        """
        
        # O-P bond 1.63S, O=P bond 1.38D
        if self.distAB >= 1.7:                              # 2024/08/13 update: changed > 1.75 to >= 1.7
            self.bondType = "long"
            return False
        elif self.distAB < 1.7 and self.distAB >= 1.5240:   # 2024/08/13 update: < 1.74 to < 1.7, and > 1.51 to >= 1.5240
            self.bondType = "single"
            return True
        elif self.distAB < 1.5240 and self.distAB >= 1.41:  # 2024/08/13 update: added resonance. < 1.5240 and >= 1.41
            self.bondType = "resonance"
            return True
        elif self.distAB < 1.41 and self.distAB >= 1.2:     # 2024/08/13 update: changed < 1.5 and > 1.2 to < 1.41 and >= 1.2
            self.bondType = "double"
            return True
        elif self.distAB < 1.2:
            self.bondType = "short"
            return False
        ### end setOxygenPhosphorusBond ###


    def setPhosphorusCarbonBond(self):
        """Phosphorus-Carbon bonds for bond assignment purposes
        """
        
        # C-P bond 1.87 avg
        if self.distAB >= 2.2:                            # 2024/08/13 update: changed > 2.2 to >= 2.2
            self.bondType = "long"
            return False
        elif self.distAB < 2.2 and self.distAB >= 1.4:    # 2024/08/13 update: changed > 1.4 and < 2.1 to >= 1.4 and < 2.2\
            self.bondType = "single"
            return True
        elif self.distAB < 1.4:                               # 2024/08/13 update: changed < 1.39 to < 1.4
            self.bondType = "short"
            return False
        ### end setPhosphorusCarbonBond ###


    def setPhosphorusHydrogenBond(self):
        """Phosphorus-Hydrogen bonds for bond assignment purposes
        """
        
        # H-P bond 1.42 avg
        if self.distAB >= 1.6:                              # 2024/08/13 update: changed > 1.6 to >= 1.6
            self.bondType = "long"
            return False
        elif self.distAB < 1.6 and self.distAB >= 1.2:      # 2024/08/13 update: changed < 1.59 and > 1.2 to < 1.6 and >= 1.2
            self.bondType = "single"
            return True
        elif self.distAB < 1.2:                             # 2024/08/13 update: changed < 1.19 to < 1.2
            self.bondType = "short"
            return False
        ### end setPhosphorusHydrogenBond ###


    def setPhosphorusNitrogenBond(self):
        """Phosphorus-Nitrogen bonds for bond assignment purposes
        """
        
        # N-P bond ~1.591A
        verbose_print("P-N bond", self.distAB, v = self.verbose)   #Is there a data point for this?
        verbose_print("need more data for this", v = self.verbose) #according to https://doi.org/10.1021/ja054467r, one of their experiments resulted in a structure with a P-N bond of "1.591A", which was described as "not unusual, being well in the range of reported bond lenghts for this unit".
        if self.distAB > 1.8:                               # 2024/08/13 update: changed from > 1.8 to >= 1.8
            self.bondType = "long"
            return False
        elif self.distAB < 1.8 and self.distAB >= 1.3:      # 2024/08/13 update: changed < 1.3 and > 1.79 to < 1.8 and >= 1.3
            self.bondType = "single"
            return True
        elif self.distAB < 1.3:                             # 2024/08/13 update: changed from < 1.29 to < 1.3
            self.bondType = "short"
            return False
        ### end setPhosphorusNitrogenBond ###


    def setPhosphorusOxygenBond(self):
        """Phosphorus-Oxygen bonds for bond assignment purposes
        """
        
        # O-P bond 1.63S, O=P bond 1.38D
        if self.distAB >= 1.7:                               # 2024/08/13 update: changed > 1.75 to >= 1.7
            self.bondType = "long"
            return False
        elif self.distAB < 1.7 and self.distAB >= 1.5240:   # 2024/08/13 update: changed < 1.74 to < 1.7, and > 1.51 to >= 1.5240
            self.bondType = "single"
            return True
        elif self.distAB < 1.5240 and self.distAB >= 1.41:  # 2024/08/13 update: added resonance. < 1.5240 and >= 1.41
            self.bondType = "resonance"
            return True
        elif self.distAB < 1.41 and self.distAB >= 1.2:     # 2024/08/13 update: changed < 1.5 and > 1.2 to < 1.41 and >= 1.2
            self.bondType = "double"
            return True
        elif self.distAB < 1.2:
            self.bondType = "short"
            return False
        ### end setPhosphorusOxygenBond ###


    def setPhosphorusPhosphorusBond(self):
        """Phosphorus-Phosphorus bonds for bond assignment purposes
        """
        
        if self.distAB == "0.0":
            self.bondType = "self"
            return False
        else:
            self.bondType = "self"
            return False
        ### end setPhosphorusPhosphorusBond ###


    def setOrder(self):
        """ set the bond order for the bond
        
        Adding a new feature. One of the features is that when a carbon is double bonded, it sees it as only 3 bonds, and then moves into error checking "possibly okay". I wonder if changing that to look at
        a bond order type function; so this way each atom checks the total bond order of that atom = single bond +1, double bond + 2, resonance +1.5. If there isn't the 'correct' number, then throw an error/look into it.
        It might not be more effective, but lets see.
        
        """
        
        if self.bondType == "self":
            self.bondOrder = 0.0
        elif self.bondType == "long":
            self.bondOrder = 0.0
        elif self.bondType == "short":
            self.bondOrder = 0.0
        elif self.bondType == "single":
            self.bondOrder = 1.0
        elif self.bondType == "resonance":
            self.bondOrder = 1.5
        elif self.bondType == "double":
            self.bondOrder = 2.0
        elif self.bondType == "triple":
            self.bondOrder = 3.0
        ### end setOrder ###


    def getBondOrder(self):
        return self.bondOrder


    def setBondSymbol(self):
        """
        bondName is to be a new elemnt, for the histogram section. It's to contain atomA/atomB's elements in alphabetical order.
        """
        
        tmp = str(self.atomA.element) + str(self.atomB.element)
        self.bondSymbol = ''.join(sorted(tmp))



class PDB:
    """
    
    """
    
    def __init__(self, file, tmp_dir = None, v = 'True'):
        self.file = file
        self.originalFile = file
        self.atoms = [] #initializing an empty list to store the atoms in the file
        self.seqDict = {}
        self.countDict = {}
        self.totalTransBondList = []
        self.totalCisBondList = []
        self.totalResBondList = []
        self.totalErrorList = []
        self.fileName = self.file
        self.tmp_dir = self.setTmpDir(tmp_dir)
        self.verbose = v
        self._methodFlow()


    def _methodFlow(self):
        """
        Goal: this method is just going to go in order until the end of the normal flow. Super easy.
        Goal here is to disconnect the individual steps from all the others.
        """

        logging.info("starting method Flow")
        self.fileCheck()
        self.parse()
        self.assignLipids()


    def setTmpDir(self, tmp_dir):
        """
        """
        
        if tmp_dir == None:
            temp = tempfile.TemporaryDirectory()
            tempPath = pathlib.Path(temp.name)
            return(tempPath)
        else:
            filepath2 = pathlib.Path(tmp_dir)
            return(filepath2)


    def fileCheck(self):
        """
        Check the filepath and extension. If it's a pdb, go into parse. If it's a .gro, convert to .pdb file then go into parse.
        """

        try:
            filepath = pathlib.Path(self.file)
        except:
            logging.error("No File detected. Please upload a pdb or gro structure file")
            return
        
        extension = filepath.suffix

        if (extension.casefold() == ".pdb".casefold()):
            # pdb file, pass this whole function
            pass
            
        # If the file is a .gro file, read it in using MDA Universe, remove the wolvent/water, and convert to pdb. Write to a temporary file, then read in that temp file, then go to parse.
        elif (extension.casefold() == ".gro".casefold()):
            universe = mda.Universe(self.file)
            group_two = universe.select_atoms("not resname SOL NA POT CLA TIP*") # NOTE: https://docs.mdanalysis.org/2.9.0/documentation_pages/core/groups.html#MDAnalysis.core.groups.AtomGroup.select_atoms selection language states we can combine these on a single call. So, this is select all that are not residue name Sol(vent) NA(sodium ion) POT (potassium ion) CLA (calcium ion) TIP3 (tip3 water model)
            
            new_ext = filepath.parent.joinpath(filepath.stem + "_updated.pdb")
            temp_ext = self.tmp_dir / str(filepath.stem + "_updated.pdb")

            group_two.write(temp_ext)
            self.file = temp_ext
        return


    def parse(self):
        """
        TODO: in parser, as it is, it makes a dictionary entry (key of the residue name and sequwence (eg DUPC1), value: list of atoms in that residue name+sequence) for each lipid in the file. I want the function to (or multiple functions):
        1. read in the file, parse out each lipid (as it does now)
        2. each lipid is to be a lipid object, with all of the functions within that.
        3. replace the dictionary with {key (res name/sequence): value lipid object from the list of atoms.
        """
             
        logging.info("Parsing file")
        verbose_print("Starting, please hold", v = self.verbose)
        verbose_print(f"parsing file {self.file}", v = self.verbose)#, {type(self.file)}")
        
        filepath = pathlib.Path(self.file)

        countLine = 0
        countDict = {}
        MODEL = None 
        with open(self.file, 'r') as f:
            lineCount = 0
            countForFun = 1
            for line in f.readlines():
                countForFun +=1
                
                if line.startswith('MODEL'): MODEL = int(line.split()[1])
                if line.startswith('ATOM'):
                    atom = Atom(line, lineCount, self.verbose)
                    lineCount += 1
                    atom.MODEL = MODEL

                    if self.segmentCheck(atom):   # True means it's a banned word, so if true, skip this atom.
                        continue
                    else: # segmentCheck is false, so continue with function
                        atom.makeAltName(self.makeNameCode(countLine))
                        countLine += 1
                        self.atoms.append(atom)

                        dictName = atom.resName+str(atom.resSeq)

                        if not self.seqDict.get(dictName):
                            # Sequence Dictionary does not have this lipid, so create a new dictionary key
                            self.seqDict[dictName] = [atom]

                            # add counter to count the number of each residue type
                            if not self.countDict.get(atom.resName):
                                self.countDict[atom.resName] = 1
                            else:
                                counter = self.countDict[atom.resName]
                                counter += 1
                                self.countDict[atom.resName] = counter

                        else:
                            # Other atoms with the same residue name and number found, so add this atom to that dictionary key 
                            self.seqDict[dictName].append(atom)


                elif line.startswith('HETATM'):
                    #Same as above but for a HETATM entry
                    atom = Atom(line, lineCount, self.verbose)
                    lineCount += 1
                    atom.MODEL = MODEL

                    if self.segmentCheck(atom):   # True means it's a banned word, so skip if true.
                        continue
                    else:
                        atom.makeAltName(self.makeNameCode(countLine))
                        countLine += 1
                        self.atoms.append(atom)

                        dictName = atom.resName+str(atom.resSeq)

                        if not self.seqDict.get(dictName):
                            # Sequence Dictionary does not have this lipid, so create new dictionary key.
                            self.seqDict[dictName] = [atom]

                            if not self.countDict.get(atom.resName):
                                self.countDict[atom.resName] = 1
                            else:
                                counter = self.countDict[atom.resName]
                                counter += 1
                                self.countDict[atom.resName] = counter
                        else:
                            self.seqDict[dictName].append(atom)
                            #see atom section for what was happening here
                
        f.close()
        logging.info("Finished Parsing file")
        ########## END FUNCTION ############


    def assignLipids(self):
        logging.info("PDB.AssignLipids")
        isError = False
        
        if len(self.seqDict) == 0:
            #print("SeqDict empty. Please select a file with lipid residues. Please submit a bug report if your file does contain lipid residues.")
            logging.warning("SeqDict is empty. Please select a file with lipid residues")
            return None
        
        countForFun = 1
        for key, value in self.seqDict.items():

            verbose_print("&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*", v = self.verbose) #should be print
            verbose_print("&*&*&*                                      &*&*&*", v = self.verbose) #should be print
            verbose_print(f"&*&*&*       Lipid being made: {key:11}  &*&*&*", v = self.verbose) #should be print
            verbose_print("&*&*&*                                      &*&*&*", v = self.verbose) #should be print
            verbose_print("&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*&*", v = self.verbose) #should be print

            logging.info(f"Assigning lipid {countForFun}: {key}")
            newLipid = Lipid(key, value, v = self.verbose)
            self.seqDict[key] = newLipid
            logging.info(f"Lipid {key} assigned as {newLipid}")

            if newLipid.structureError:
                verbose_print(f"ERROR found in structure of {key}: {newLipid.bondErrorList}", v = self.verbose) #should be print
                isError = True
            
            countForFun += 1
    
        verbose_print("", v = self.verbose) #should be print
        verbose_print("**************************************************", v = self.verbose)
        verbose_print("******                                      ******", v = self.verbose)
        verbose_print("******       Finished assigning Lipids      ******", v = self.verbose)
        verbose_print("******                                      ******", v = self.verbose)
        verbose_print("**************************************************", v = self.verbose)
        
        logging.info("Finished assigning lipids")
        if isError:
            for key, value in self.seqDict.items():
                 if value.structureError:
                     verbose_print(f"Error found in {key}, please check structure")
                     logging.warning(f"Error found in {key}, please check structure")

        summary = self.makeLipidSummaryShiny()

        verbose_print(summary, v = self.verbose)
        verbose_print(f"Updated dictionary: {self.seqDict}")
        logging.info("Finished")
        ############# END FUNCTION ###############


    def segmentCheck(self, atom):
        """ Function to determine if the segment ID implies this is not a lipid.
        
        In short, depending on the software used to generate the PDB file, the segment tag may be blank, may have a tag for membrane,
        a tag for a protein chain, if it's an ion, water models, or the name of a lipid.
        So I want to separate out by different segments. This way we're saving the lipid information.
        
        One thing we can do: save a list (well, tuple) of terms we know aren;'t lipids, and then we can compare the string segment ID
        to this (in a different function)
        """

        found = False
        if any(atom.segmentID.upper() in l for l in [constants2.DNA_RESIDUES, constants2.RNA_RESIDUES,
                                             constants2.AMINO_ACID_RESIDUES, constants2.OTHER_AA_RESIDUES,
                                             constants2.SOLVENT_RESIDUES, constants2.ION_RESIDUES]):
            found = True
        elif atom.segmentID.startswith(constants2.STARTWITH_RESIDUES):
            found = True
        else:
            pass
        
        return found
        ######### END OF FUNCTION ##########


    def getTotalCisBondsShiny(self, verb = None):
        """
        Goal is to make a list of all the lipids within the PDB that have a cis bond. Return the names of these lipids.
        this is to go into Shiny for various purposes. Because this is the PDB tab, it doesn't matter where in the lipid, just
        if the lipid does.
        """
        
        if verb == None:
            verb = self.verbose
        numCisBonds = 0
        lipidsWithCisBonds = []
        totalCisBonds = []
        
        for key, value in self.seqDict.items():
            verbose_print(f"key is {key}: value is {value}", self.verbose)
            if value.cBondList == []:    # If there are no cis bonds, move to the next lipid
                verbose_print(f"no Cis bonds detected in lipid {key}", v = verb)
                continue
            
            verbose_print(f"number of cis bonds pre: {numCisBonds}", v = verb)
            numCisBonds += len(value.cBondList)
            verbose_print(f"number of cis bonds post: {numCisBonds}", v = verb)
            
            cisList = [key, value.cBondList]
            totalCisBonds.append(cisList)
            verbose_print(f"where are the bonds? {totalCisBonds}", v = verb)

            lipidsWithCisBonds.append(key)
        
        return(lipidsWithCisBonds)
        ######### END OF FUNCTION ##########


    def getTotalNGLCis(self, verb = None):
        """

        """
        
        cisSeqNumbers = []

        for key, value in self.seqDict.items():
            if value.cBondList == []:
                verbose_print(f"no cis bonds detected in lipid {key}", self.verbose)
                continue

            cisSeqNumbers.append(value.atoms[0].resSeq)

        return(cisSeqNumbers)


    def getTotalTransBondsShiny(self, verb = None):
        """
        Goal is to make a list of all the lipids within the PDB that have a trans bond. Return the names of these lipids.
        This is to go into Shiny for various purposes. Because this is the PDB tab, it doesn't matter where in the lipid, just
        if the lipid does.
                
        """
        if verb == None:
            verb = self.verbose
        
        numTransBonds = 0
        lipidsWithTransBonds = []
                
        for key, value in self.seqDict.items():
            verbose_print(f"key is {key}: value is {value}", self.verbose)
            if value.tBondList == []:    # If the list is empty, continue to next lipid entry
                verbose_print(f"no trans bonds detected in lipid {key}", v = verb)
                continue

            lipidsWithTransBonds.append(key)
        
        return(lipidsWithTransBonds)
        ######### END OF FUNCTION ##########


    def getTotalNGLTrans(self, verb = None):
        """

        """
        transSeqNumbers = []

        for key, value in self.seqDict.items():

            if value.tBondList == []: # if the list is empty, move to next dictionary entry
                verbose_print(f"no trans bonds detected in lipid {key}", v = verb)
                continue

            transSeqNumbers.append(value.atoms[0].resSeq)

        return(transSeqNumbers)


    def getTotalResBondsShiny(self, verb = None):
        """
        Goal is to make a list of all the lipids within the PDB that have resonance bonds bond. Return the names of these lipids.
        This is to go into Shiny for various purposes. Because this is the PDB tab, it doesn't matter where in the lipid, just
        if the lipid does.
                
        """
        if verb == None:
            verb = self.verbose
        
        numResBonds = 0
        lipidsWithResBonds = []
        
        for key, value in self.seqDict.items():
            verbose_print(f"key is {key}: value is {value}", self.verbose)

            if value.resBondList == []:    #this may not even be necessary. If the list is empty, nothing gets added. Although that might break later.
                value.getResonanceBonds()
                if value.resBondList == []:
                    verbose_print(f"no res bonds detected in lipid {key}", v = verb)
                    continue

            lipidsWithResBonds.append(key)
        
        return(lipidsWithResBonds)
        ######### END OF FUNCTION ##########


    def getTotalNGLResonance(self, verb = None):
        """

        """
        resSeqNumbers = []

        for key, value in self.seqDict.items():
            verbose_print(f"key is {key}, value is {value}", self.verbose)

            if value.resBondList == []:
                # No resonance bonds detected, so run getResonanceBonds to populate the resBondList.
                value.getResonanceBonds()
                if value.resBondList == []: #again, no resonance bonds, so skip
                    verbose_print(f"no res bonds detected in lipid {key}", v =verb)
                    continue

            resSeqNumbers.append(value.atoms[0].resSeq)

        return(resSeqNumbers)


    def getNumLipids(self):
        """
        This might just be return the size of the dictionary.
        
        For now just that
        """
        
        return len(self.seqDict)


    def getTotalErrorsShiny(self, verb = None):
        """
        Goal is to make a list of all the lipids within the PDB that have a cis bond. Return the names of these lipids.
        this is to go into Shiny for various purposes. Because this is the PDB tab, it doesn't matter where in the lipid, just
        if the lipid does.
        """
        
        if verb == None:
            verb = self.verbose
        numCisBonds = 0
        lipidsWithCisBonds = []
        totalErrors = []
        
        for key, value in self.seqDict.items():
            if value.structureError:
                totalErrors.append(key)

        return(totalErrors)


    def getTotalNGLError(self, verb = None):
        """

        """
        
        errorSeqNumbers = []

        for key, value in self.seqDict.items():
            if not value.structureError:
                # No errors detected, so continue to next entry in the dictionary
                continue
            elif value.structureError:
                errorSeqNumbers.append(value.atoms[0].resSeq)

        return(errorSeqNumbers)
    

    
    
    def makeAllPDBStr(self):
        """
        Idea for this function: take the PDB file, and save it as a file that can be opened in something like VMD.
        Laying the basis for a GUI interaction where I can feed the PDB list/file into VMD, but have things coloured differently. I don't know how that would work.
        
        IDea: make a single PDB file containing all of the lipids.
        So to make this:
        make a header for the entire file.
        For each of the lipids within the dictionary, get the lines - call the makePDB function? but without the header or footer.
        Make footer.
        Save file (todo - currently returns the string)
        
        """
        
        strFormat = ""

        if type(self.file) is pathlib.WindowsPath:
            print("WindowsPath")
            s = str(self.file.stem)
        elif type(self.file) is str:
            s = self.file[self.file.rindex("/")+1:self.file.rindex(".pdb")]    #remove the file path
        today = date.today()
        d = today.strftime("%Y-%m-%d")
        
        strFormat += "HEADER    PDB file " + s + " GENERATED ON: " + d +"\n"
        strFormat += "TITLE     STRUCTURE OF LIPIDS FOR MOLECULAR SIMULATION PURPOSES\n"
        strFormat += "AUTHOR    G.S.V.MCDOWELL,M.CUPERLOVIC-CULF,NATIONAL RESEARCH COUNCIL OF CANADA\n"
        
        pdbList = []
        for k, v in self.seqDict.items():
            pdbList.append(v.makePDBAtomBlock())
            #pdbList.append(v.makeAltPDBAtomBlock())
        
        for s in pdbList:
            strFormat += s
        
        strFormat += "END\n"
        
        return strFormat
        ########## END FUNCTION ############
    
    
    

    
    
    def makeNameCode(self, numAtom):
        """
        Goal for this function/method is to take in a number, and then return a "code". so, the number is the number of the atom, the code is a unique value between 0 and 238328. this code is made from numbers 0-9, a-z, and A-Z. This is to make unique values for the large total PDB files.
        """
        
        wrdOpts = ['0','1','2','3','4','5','6','7','8','9','a','b','c','d','e',
                   'f','g','h','i','j','k','l','m','n','o','p','q','r','s','t',
                   'u','v','w','x','y','z','A','B','C','D','E','F','G','H','I',
                   'J','K','L','M','N','O','P','Q','R','S','T','U','V','W','X',
                   'Y','Z']
        lenWrdOpts = len(wrdOpts)
        maximum = lenWrdOpts**3
        t1 = 0
        t2 = 0
        t3 = 0
        
        if numAtom >= maximum:
            print("Error: Number too high, exiting makeNameCode")
            return
        elif numAtom < lenWrdOpts:
            t1 = numAtom
        else:
            t1 = int(numAtom % lenWrdOpts)
            if (numAtom / lenWrdOpts) < lenWrdOpts:
                t2 = int(numAtom / lenWrdOpts)
            else:
                temp = numAtom / lenWrdOpts
                t2 = int(temp % lenWrdOpts)
                t3 = int(temp / lenWrdOpts)
        
        return f"{wrdOpts[t3]}{wrdOpts[t2]}{wrdOpts[t1]}"
        
        
        
    
    
    def showNetwork(self):
        """plot the relative locations of the lipids in the membrane
        
        Idea for this is to grab the center/middle/median from each of the lipids, then put these in a figure.
        I want to do a graph/networkx, but I am having difficulty getting that to work. So, instead, I'll use matplotlib.
        
        Need to get it to be a 3d/interactable graph, but that will come later. Or with Shiny. TBD.
        """
        
        from mpl_toolkits.mplot3d import proj3d
        
        #variables to initialize. These are to hold all the x/y/z coordinates from the points.
        xCoords = []
        yCoords = []
        zCoords = []
        atomNames = []
        totalList = []
        totalList.append(["Lipid", "xCoord","yCoord","zCoord"])
        
        # for each atom in the dictionary, collect and parse out the coordinates
        for key, value in self.seqDict.items():
            entryList = []
            atomNames.append(key)
            xCoords.append(value.getLipidCenter()[0])
            yCoords.append(value.getLipidCenter()[1])
            zCoords.append(value.getLipidCenter()[2])

            entryList.append(key)
            entryList.append(value.getLipidCenter()[0])
            entryList.append(value.getLipidCenter()[1])
            entryList.append(value.getLipidCenter()[2])

            totalList.append(entryList)

        return(totalList)
        

    def setPDBCenter(self):
        """
        Set the center for all of the lipids in the uploaded PDB file.
        1. run showNetwork to get the list of lipid centroids.
        2. Collect the z coordinate from all of these lipids.
        3. Find the mean of the Z coordinates
        4. return the mean value, to use in shiny to set the upper/lower leaflet.
        """

        PDBCoords = self.showNetwork()
        zCoords = []

        for lip in PDBCoords[1:]:
            zCoords.append(lip[3]) #remember, from show network, its Lipid, XCoord, YCoord, ZCoord.

        meanZ = statistics.mean(zCoords)

        return meanZ


    def pdbBondListsShiny(self):
        """
        "small membrane"/PDB. Start with the header (newType, Dist, bondAtoms2), then for each entry in the pdb, go through and add the bondListsString.
        Return at the end
        """

        bondString = "newType,Dist,bondAtoms2\n"

        for key, value in self.seqDict.items():
            bondString += value.bondListsString()
            bondString += "\n"

        return bondString


    def getLipidNames(self):
        """
        Method to determine the names of the lipids within the seqDict, and return them as a list. Super simple, as it's just the keys of the dictionary

        """

        if len(self.seqDict) == 0:
            return

        lipNames = []
        for k in self.seqDict:
            lipNames.append(str(k))

        return lipNames


    def makeLipidSummaryShiny(self):
        """
        To provide the summary for rShiny. Going to attempt to do this as a string being returned. Worst case, JSON file.
        """

        errorList = self.getTotalErrorsShiny()
        if len(errorList) <= 0:
            errorNum = 0
            errorString = "None"
        else:
            errorNum = len(errorList)
            errorString = ""
            
            for e in range(len(errorList)-1): #go through the list, and add all the elements, plus ", " until we get to the second last element.
                errorString += errorList[e] + ", "
            errorString += errorList[len(errorList)-1] # add the last element without a comma. formatting to be: X, Y, Z, AA

        lipList = self.getLipidNames()
        if len(lipList) <= 0:
            lipString = "None"
            lipNum = 0
        else:
            lipNum = len(lipList)
            lipString = ""
            for l in range(len(lipList)-1): #see error logic, but it's the same
                lipString += lipList[l] + ", "
            lipString += lipList[len(lipList)-1]

        cisList = self.getTotalCisBondsShiny()
        if len(cisList) <= 0:
            cisString = "None"
            cisNum = 0
        else:
            cisNum = len(cisList)
            cisString = ""
            for c in range(len(cisList)-1): #see error logic, so it's the same
                cisString += cisList[c] + ", "
            cisString += cisList[len(cisList)-1]

        transList = self.getTotalTransBondsShiny()
        if len(transList) <= 0:
            transString = "None"
            transNum = 0
        else:
            transNum = len(transList)
            transString = ""
            for t in range(len(transList)-1):
                transString += transList[t] + ", "
            transString += transList[len(transList)-1]
        
        seqDictSummary = "Printing Summary Data: <br> \n"
        seqDictSummary += "- Number of lipids detected: " + str(self.getNumLipids()) + " <br> \n"
        seqDictSummary += "-> Lipids present: " + lipString + " <br> \n"
        seqDictSummary += "- Number of lipids with errors detected: " + str(errorNum) + " <br> \n"
        seqDictSummary += "-> Lipids with errors: " + errorString + " <br> \n"
        seqDictSummary += "- Number of lipids with cis bonds detected: " + str(cisNum) + " <br> \n"
        seqDictSummary += "-> Lipids with cis bonds: " + cisString + " <br> \n"
        seqDictSummary += "- Number of lipids with trans bonds detected: " + str(transNum) + " <br> \n"
        seqDictSummary += "-> Lipids with trans bonds: " + transString

        return(seqDictSummary)


    def makeLipidSummaryShinyForDownload(self):
        """
        To provide the PDB Summary to download from rShiny.
        
        This function is for the download.
        Called from Shiny, returns the text to download for the user
        """

        seqDictSummary = ""

        lipString, errorString, cisString, transString, errorNum, cisNum, transNum = self.makeLipidSummaryShiny_V2()

        seqDictSummary = "Printing Summary Data: <br> \n"
        seqDictSummary += "- Number of lipids detected: " + str(self.getNumLipids()) + " <br> \n"
        seqDictSummary += "-> Lipids present: " + lipString + " <br> \n"
        seqDictSummary += "- Number of lipids with errors detected: " + str(errorNum) + " <br> \n"
        seqDictSummary += "-> Lipids with errors: " + errorString + " <br> \n"
        seqDictSummary += "- Number of lipids with cis bonds detected: " + str(cisNum) + " <br> \n"
        seqDictSummary += "-> Lipids with cis bonds: " + cisString + " <br> \n"
        seqDictSummary += "- Number of lipids with trans bonds detected: " + str(transNum) + " <br> \n"
        seqDictSummary += "-> Lipids with trans bonds: " + transString

        return(seqDictSummary)


    def makeLipidSummaryShinyForDisplay(self):
        """
        To provide the PDB Summary to display in rShiny.

        ForDisplay: show the numbers, not the values.
        Called from Shiny, returns the text to display to the screen.
        """

        seqDictSummary = ""

        lipString, errorString, cisString, transString, errorNum, cisNum, transNum = self.makeLipidSummaryShiny_V2()

        seqDictSummary = "Printing Summary Data: <br> \n"
        seqDictSummary += "- Number of lipids detected: " + str(self.getNumLipids()) + " <br> \n"
        seqDictSummary += "- Number of lipids with errors detected: " + str(errorNum) + " <br> \n"
        seqDictSummary += "- Number of lipids with cis bonds detected: " + str(cisNum) + " <br> \n"
        seqDictSummary += "- Number of lipids with trans bonds detected: " + str(transNum) + " <br> \n"
        
        return(seqDictSummary)


    def makeLipidSummaryShiny_V2(self):
        """
        The function to generate the components of the string to return to shiny for display or download.
        """
        
        #get Lipid string information
        lipList = self.getLipidNames()

        if len(lipList) <= 0:
            lipString = "None"
            lipNum = 0
        else:
            lipNum = len(lipList)
            lipString = ""
            for l in range(len(lipList)-1): #see error logic, but it's the same
                lipString += lipList[l] + ", "
            lipString += lipList[len(lipList)-1]
        
        errorList = self.getTotalErrorsShiny()
        
        if len(errorList) <= 0:
            errorNum = 0
            errorString = "None"
        else: #1 or more errors
            errorNum = len(errorList)
            errorString = ""
            
            for e in range(len(errorList)-1): #go through the list, and add all the elements, plus ", " until we get to the second last element.
                errorString += errorList[e] + ", "
            errorString += errorList[len(errorList)-1] # add the last element without a comma. formatting to be: X, Y, Z, AA
        
        cisList = self.getTotalCisBondsShiny()
        if len(cisList) <= 0:
            cisString = "None"
            cisNum = 0
        else:
            cisNum = len(cisList)
            cisString = ""
            for c in range(len(cisList)-1): #see error logic, so it's the same
                cisString += cisList[c] + ", "
            cisString += cisList[len(cisList)-1]

        transList = self.getTotalTransBondsShiny()
        if len(transList) <= 0:
            transString = "None"
            transNum = 0
        else:
            transNum = len(transList)
            transString = ""
            for t in range(len(transList)-1):
                transString += transList[t] + ", "
            transString += transList[len(transList)-1]

        return lipString, errorString, cisString, transString, errorNum, cisNum, transNum


    def makeLipidSummaryCSVShiny(self):  
        """
        Companion to the Lipid.lipidSummaryCSV. Effectively, make a string that is the titles (name, number of cis bonds, number of trans bonds, number of resonance bonds, number of errors) and then the entries for each lipid within the pdb file, then return. This is to be taken from Shiny, put into a dataframe, so it can be downloaded as a csv.
        """
        summaryCSVText = "LipidName,NumberCisBonds,NumberTransBonds,NumberResonanceBonds,NumberErrors\n"

        for key, value in self.seqDict.items():
            summaryCSVText += value.lipidSummaryCSVString
        
        return(summaryCSVText)
    