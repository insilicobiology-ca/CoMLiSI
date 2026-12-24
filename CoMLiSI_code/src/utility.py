# utility.py

import time
import Point
import math



TIMESEC = int(time.time())
FILENAMETEXT = str(TIMESEC) + "_tester.txt"

def verbose_print(*args, v = 'False'):
    #print("in verbose print with: " + str(len(args)))
    #print("v is: " + str(v))
    #print(int(time.time()))
    
    #timeSec = int(time.time())
    #fileNameText = str(timeSec) + "_bigMembrane.txt"
    
    if v == 'true' or v == 'True':
        with open(FILENAMETEXT, 'a') as f:
            for arg in args:
#           print(arg, end=' ')
                f.write(str(arg) + '\n')
        #print()


def rotamerName(angle: int) -> str:
    """
    take in the angle, and return the rotamer name.
    i.e.: sp, +sc, +ac, ap, -ac, -sc

     sp :    0 +/- 30; -30  <-> +30
    +sc :   60 +/- 30; +30  <-> +90
    +ac :  120 +/- 30; +90  <-> +150
     ap :  180 +/- 30; +150 <-> -150
    -ac : -120 +/- 30; -90  <-> -150
    -sc :  -60 +/- 30; -30  <-> -90
    """

    if angle >= -30 and angle <= 30:
        return "sp"
    elif angle > 30 and angle <= 90:
        return "+sc"
    elif angle > 90 and angle <= 150:
        return "+ac"
    elif angle > 150 and angle <= 180:
        return "ap"
    elif angle < -150 and angle >= -180:
        return "ap"
    elif angle < -90 and angle >= -150:
        return "-ac"
    elif angle < -30 and angle >= -90:
        return "-sc"
    else:
        return f"unknown angle: {angle}"

def dist_Point(A: Point, B: Point) -> float:
    xdif = (B.x-A.x)**2
    ydif = (B.y-A.y)**2
    zdif = (B.z-A.z)**2
    # print(xdif)
    # print(ydif)
    # print(zdif)
    distance = math.sqrt(xdif + ydif + zdif)
    #print(distance)
    return distance

def angle_Point(A: Point, B: Point, C: Point) -> float:
    """
    angle between two vectors: 
                   (Ax*Bx + Ay*By + Az*Bz)
    cos(t) = ---------------------------------------
             (sqrt(Ax2+Ay2+Az2) * sqrt(Bx2+By2+Bz2))

    in the above, A is a vector, B is a vector. From the three points, it would be:
    A = AB, B = BC
    
    to make the vectors from the xyz points:
    AB = Bx-Ax, By-Ay, Bz-Az
    BC = Cx-Bx, Cy-By, Cz-By

    So, do the conversion to vector (or not) and then go from there.
    """
    #ABx = B.x-A.x
    #ABy = B.y-A.y
    #ABz = B.z-A.z
    BAx = A.x-B.x
    BAy = A.y-B.y
    BAz = A.z-B.z
    BCx = C.x-B.x
    BCy = C.y-B.y
    BCz = C.z-B.z

    #dot = (ABx*BCx) + (ABy*BCy) + (ABz*BCz)
    dot = (BAx*BCx) + (BAy*BCy) + (BAz*BCz)
    
    magAB = dist_Point(A,B)
    magBC = dist_Point(B,C)

    #print(f"dot: {dot}")
    #print(f"magnitude AB: {magAB}")
    #print(f"magnitude BC: {magBC}")

    cosT = dot/(magAB*magBC)
    #print(f"cosT: {cosT}")

    T = math.acos(dot/(magAB*magBC)) * 180 / math.pi #in deg
#    T = T* 180/math.pi #switch to degrees
    # print(f"angle: {T} with type: {type(T)}")
    return T

def dihedral_Point(A: Point, B: Point, C: Point, D: Point) -> float:
    """
    From charmm gui lesson 9 (https://charmm-gui.org/?doc=lecture&module=scientific&lesson=9)
    
    """

    BAx = A.x-B.x
    BAy = A.y-B.y
    BAz = A.z-B.z
    BCx = C.x-B.x
    BCy = C.y-B.y
    BCz = C.z-B.z
    CBx = B.x-C.x
    CBy = B.y-C.y
    CBz = B.z-C.z
    CDx = D.x-C.x
    CDy = D.y-C.y
    CDz = D.z-C.z

    # Cross vectors
    #BA x BC. CB x CD
    # a x b = (a2b3-a3b2)i + (a3b1-a1b3)j + (a1b2 - a2b1)k (1 = x, 2 = y, 3 = z)
    CBABCx = (BAy*BCz) - (BAz*BCy)
    CBABCy = (BAz*BCx) - (BAx*BCz)
    CBABCz = (BAx*BCy) - (BAy*BCx)

    CCBCDx = (CBy*CDz) - (CBz*CDy)
    CCBCDy = (CBz*CDx) - (CBx*CDz)
    CCBCDz = (CBx*CDy) - (CBy*CDx)

    dot = (CBABCx * CCBCDx) + (CBABCy*CCBCDy) + (CBABCz*CCBCDz)
    Den = math.sqrt(CBABCx**2 + CBABCy**2 + CBABCz**2) * math.sqrt(CCBCDx**2 + CCBCDy**2 + CCBCDz**2)

    i = BAy*CDz - BAz*CDy
    j = BAz*CDx - BAx*CDz
    k = BAx*CDy - BAy*CDx
    f = i*BCx + j*BCy + k*BCz

    #print("Dihedral point")
    #print(f)

    # dihed = math.acos(dot/Den) * 180/math.pi

    if f >= 0:
        dihed = math.acos(dot/Den) * 180/math.pi
    else:
        dihed = -1* math.acos(dot/Den)*180/math.pi

    # print(f"Dihedral angle: {dihed}, with type {type(dihed)}")
    return dihed


    
    
    
    
# if __name__ == '__main__':
#     main()
    
# def main():
#     if len(sys.argv) != 1:
#         print(f"Expected one argument, path of PDB file to read. Received {len(sys.argv)} instead.")
#         return
    
#     pdb = PDB(sys.argv[1])
#     pdb.getTotalCisBonds()   #print the cis bonds and their locations to the screen
#     pdb.getTotalTransbonds() #print trans bonds and their locations to the screen
#     pdb.getTotalErrors()     #print the errors and their locations to the screen
#     pdb.getAdjMatrices()     #print all of the adjacency matrices to the screen
    
#     pdb.zipPDBFiles()        #save the new pdb files, and vmd scripts to a zip file
    
