# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered hilar vascular walls with distinct arterial and venous fluid lumina."""
from math import cos, pi, sin
from bronchial_chart import add, cross, mul, sub, unit, project

VESSELS={
 'right-pulmonary-artery':[(-.009,.061,.035,.009),(-.023,.062,.033,.008),(-.039,.060,.032,.007),(-.054,.056,.029,.0065),(-.071,.051,.027,.005)],
 'left-pulmonary-artery':[(.011,.070,.026,.009),(.022,.080,.022,.008),(.035,.080,.014,.007),(.051,.073,.003,.0065),(.068,.068,-.003,.005)],
 'right-superior-pulmonary-vein':[(-.013,.019,.064,.008),(-.033,.024,.061,.007),(-.055,.029,.055,.006),(-.076,.038,.052,.005)],
 'right-inferior-pulmonary-vein':[(-.011,-.023,.046,.008),(-.034,-.019,.035,.007),(-.057,-.014,.024,.006),(-.077,-.010,.012,.005)],
 'left-superior-pulmonary-vein':[(.013,.021,.058,.008),(.035,.030,.054,.007),(.056,.035,.050,.006),(.075,.036,.048,.005)],
 'left-inferior-pulmonary-vein':[(.010,-.025,.043,.008),(.032,-.022,.036,.007),(.055,-.018,.024,.006),(.074,-.014,.013,.005)],
}

def rings(vessel,inner):
    path=VESSELS[vessel]
    rows=[]
    for i,pose in enumerate(path):
        origin=pose[:3]; r=pose[3]+(0. if inner else .0014)
        direction=unit(sub(path[min(i+1,len(path)-1)][:3],path[max(i-1,0)][:3]))
        u=unit(project((0.,0.,1.),direction))
        v=cross(u,direction)
        rows.append([add(origin,add(mul(u,r*cos(2*pi*n/24)),mul(v,r*sin(2*pi*n/24)))) for n in range(24)])
    return rows
