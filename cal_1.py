import dearpygui.dearpygui as dpg
import numpy as np
import math
from PIL import Image
import os
import geometries_images


def weight_function_calculator(M1, M2, M3, a, x , Fn):
    """Calculates the weight function m(x,a) using the universal formula."""
    if a <= x or a - x <= 1e-9:
        return float('inf')
    t = 1 - (x / a)
    m_val = (2 / math.sqrt(2 * math.pi * (a - x))) * \
            (1 + M1 * math.pow(t, 0.5) + M2 * t + M3 * math.pow(t, 1.5)) * Fn
    return m_val

def calc_params_infinite_plate(a):
    return 0.0698747,-0.0904839 , 0.427203 , 1

def calc_params_center_crack_finite_width(a, w):
    S =  a / w
    M1 = (0.06987+0.40117 * S -5.5407* S ** 2 +50.0886 * S ** 3 -
          200.699 * S ** 4+ 395.552 * S ** 5 - 377.939*S **6 +
          140.218 *S ** 7)
    M2 = (0.09049 - 2.14886 * S +22.5325 * S ** 2 -89.6553 * S ** 3 +
          210.599 * S ** 4 - 239.445 *S **5 + 111.128 * S **6)
    M3 = (0.427216 +2.56001* S -29.6349* S ** 2 +138.4 * S ** 3 -
          347.255 * S ** 4 + 457.128 *S **5 - 295.882 *S **6 + 68.1575 * S**7)
    Fn = 1
    return M1, M2, M3 , Fn

def calc_params_semi_infinite_edge(a):
    return 0.0719768 , 0.246984, 0.514465 , 1

def calc_params_edge_crack_finite_width(a, w):
    S = a / w
    M1 = (0.0719768-1.51346 * S - 61.1001 * S ** 2 + 1554.95 * S ** 3 - 14583.8 * S ** 4 + 71590.7 * S **5  -
          205384 * S ** 6 + 356469 * S ** 7 - 368270 * S ** 8 + 208233 * S ** 9 - 49544 * S ** 10)
    M2 = (0.246894 + 6.47583 * S + 176.456 * S ** 2 - 4058.76 * S ** 3 + 37303.8 * S ** 4 - 181755 * S ** 5 +
          520551 * S ** 6 - 904370 * S ** 7 + 936863 * S ** 8 - 531940 * S ** 9 + 127921 * S ** 10)
    M3 = (0.529659 - 22.3235 * S + 532.074 * S ** 2  - 5479.53 * S ** 3 +28592.2 * S ** 4 -81388.6 * S ** 5 +
          128746 * S ** 6 - 106246 * S ** 7 + 35780.7 * S ** 8)
    Fn = 1
    return M1, M2, M3 , Fn


def calc_params_double_edge_crack(a, w):
    S = a / w
    M1 = (0.08502 - 0.0223 * S - 1.41028 * S ** 2 + 4.64559 * S ** 3 - 19.6924 * S ** 4 - 148.266 * S ** 5 +
          336.837 * S ** 6 - 336.591 * S ** 7 + 127.009 * S ** 8)
    M2 = (0.2234 - 0.6146 * S + 11.1687 * S ** 2 - 56.5326 * S ** 3 + 151.937 * S ** 4 -182.634 * S ** 5 +
          86.4731 * S ** 6)
    M3 = (0.4983+ 0.7512 * S - 10.5597 * S ** 2 + 47.9251 * S ** 3 - 115.933 * S ** 4 + 131.976 * S ** 5 -
          59.8893 * S ** 6)
    Fn = 1
    return M1, M2, M3 , Fn

#  -----2D geometries(Point A - Deepest) -----

def calc_params_penny_crack(a):
    return -0.646714, 0.303783, 0.527654 , 1


def calc_params_shallow_semi_elliptical_a(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = 1 + 1.464*s1 ** 1.65
    A0 = 1.0929 + 0.2581*s2 - 0.7703 * s2 **2 + 0.4394 * s2 ** 3
    A1 = 0.456 - 3.045* s2 -2.007 * s2 **2 + (0.147 + s2**0.688) ** -1
    A2 = 0.995 - (0.027 + s2)**-1 + 22*(1 - s2)**9.953
    A3 = -1.459 + (0.014 + s2) ** -1 -24.211*(1 - s2)**8.071

    B0 = 0.4537 + 0.1231 * s2 - 0.7412 * s2 ** 2 + 0.460 * s2 ** 3
    B1 = -1.652 +1.665 * s2 -0.534 * s2 ** 2 + (0.198 + s2 ** 0.846) ** -1
    B2 = 3.148 - 3.126*s2 - ( 0.041 + s2) ** -1 + 17.259 * ( 1- s2) ** 9.286
    B3 = -4.228 + 3.643 * s2 +(0.020 + s2) ** -1 - 21.924 * (1 - s2) ** 9.203

    Y0 = A0 + A1*(s1** 2) + A2 * (s1 ** 4) + A3 * ( s1 ** 6)
    Y1 = B0 + B1 * s1**2 + B2 * s1 ** 4 + B3 * s1 ** 6

    M1a = (2 *np.pi / np.sqrt(2 * Q)) * (2 * Y0 - 3 * Y1) - (24/5)
    M2a = 3.0
    M3a = (6 * np.pi / np.sqrt(2 * Q)) *(2 * Y1 - Y0) + ( 8/5)
    Fn = 1
    return M1a, M2a, M3a , Fn


def calc_params_deep_semi_elliptical_a(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = (1 + 1.464*s1 ** 1.65)*(s2)**2

    A0 = 1.13047 + 0.12945 * s2 - 0.03526 * s2 ** 2
    A1 = 1.08461 - 1.01106 * s2 - 0.2454 * s2 ** 2
    A2 = 0.7855 + 0.5517 * s2 - 0.0934 * s2 ** 2


    B0 = 0.5044 - 0.2609*s2 - 0.0529* s2 ** 2
    B1 = 0.7259 -0.6352 * s2 + 0.1492 * s2 ** 2
    B2 = -0.6459 +0.4177 * s2 - 0.0731*s2**2

    Y0 = A0 + A1 * (s1 ** 2) + A2 * (s1 ** 4)
    Y1 = B0 + B1 * s1 ** 2 + B2 * s1 ** 4

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (2 * Y0 - 3 * Y1) - (24/5)
    M2a = 3.0
    M3a = (6*np.pi / np.sqrt(2 * Q))*(2 * Y1 - Y0) + (8/5)
    Fn = 1
    return M1a, M2a, M3a , Fn


def calc_params_quarter_elliptical_a(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = 1 + 1.464 * s1 ** 1.65

    A0 = 1.041 -0.016 * s2 + 0.186*s2**2 - 0.111*s2 **3
    A1 = 1.08461 + 1.953 * s2 - 1.31 * s2**2 - 0.028 * s2 ** 3
    A2 = 0.7855 -13.216 *s2 +6.747 * s2 **2- 1.918* s2 ** 3
    A3 = -1.293 + 1.857 *s2 + 12.906 * s2 **2  - 13.441*s2 ** 3
    A4 = -0.572 + 3.073 *s2 - 10.797 * s2 **2  +8.393 * s2 ** 3

    B0 = 0.5 - 0.323 * s2 + 0.213 * s2 ** 2 - 0.052 * s2 ** 3
    B1 = -0.507 + 1.373 * s2 - 0.740 * s2 ** 2 - 0.184 * s2 ** 3
    B2 = 3.468 -9.028 * s2 + 6.349 * s2 ** 2 - 0.135 * s2 ** 3
    B3 = -1.359 + 1.731 * s2 + 5.357 * s2 ** 2 - 6.370 * s2 ** 3
    B4 = -0.162 + 2.977 * s2 - 8.250 * s2 ** 2 + 5.804 * s2 ** 3

    Y0 = A0 +A1*s1 + A2 * s1**2 + A3 * s1 **3 + A4 * s1 ** 4
    Y1 = B0 + B1 * s1 + B2 * s1 ** 2 + B3 * s1 ** 3 + B4 * s1 ** 4

    M1a = (2*np.pi / np.sqrt(2 * Q)) * (1.319 - 0.493 * s1) - 2
    M2a = 3.0
    M3a = (6*np.pi / np.sqrt(2 * Q))*(2*Y1 - Y0) + (8/5)
    Fn = 1
    return M1a, M2a, M3a , Fn

#  ---- 2D geometries ( point B -Surface) ----

def calc_params_shallow_semi_elliptical_b(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = 1 + 1.464*s1 ** 1.65
    C0 = 1.29782 - 0.1548*s2 - 0.0185 * s2 ** 2
    C1 = 1.5083 - 1.3219 * s2 + 0.5128 * s2 ** 2
    C2 = -1.101 - 0.879 * (0.157 + s2) ** -1

    D0 = 1.2687 - 1.0642 * s2 - 1.464 * s2 ** 2 - 0.7250
    D1 = 1.1207 - 1.2289 * s2 + 0.5876 * s2 ** 2
    D2 = 0.190 - 0.199 * (0.035 + s2) ** -1

    F0 = (C0 + C1* s1**2 + C2 * s1 ** 4 )*np.sqrt(s2)
    F1 = (D0 + D1* s1**2 + D2 * s1 ** 4 )*np.sqrt(s2)

    M1b = (3 * np.pi / np.sqrt(Q))*(5 * F1 - 3*F0) - 8
    M2b = (15 * np.pi / np.sqrt(Q))*(2 * F0 - 3 *F1) + 15
    M3b =(3 * np.pi / (np.sqrt(Q)))*(10 * F1 - 7 * F0) - 8
    Fn = 1
    return M1b, M2b, M3b , Fn


def calc_params_deep_semi_elliptical_b(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = (1 + 1.464 * s1 ** 1.65)*s2**2
    C0 = 1.33469 - 0.29091 * s2 - 0.08125 * s2 ** 2
    C1 = 1.757673 - 1.5275 * s2 + 0.37185 * s2 ** 2
    C2 = 0.08429 - 0.4423 * s2 - 0.1894 * s2**2

    D0 = 1.11855 - 0.2065 * s2 +0.0781 * s2 ** 2
    D1 = 1.15312- 0.98743 * s2 + 0.23315 * s2 ** 2
    D2 = 0.2246- 0.4784 * s2 +0.1864 * s2 ** 2

    F0 = (C0 + C1 * s1 ** 2 + C2 * s1 ** 4) * np.sqrt(s2)
    F1 = (D0 + D1 * s1 ** 2 + D2 * s1 ** 4) * np.sqrt(s2)


    M1b = (3 * np.pi / np.sqrt(Q))*(5* F1 - 3* F0) - 8
    M2b = (15 * np.pi / np.sqrt(Q))*(2* F1 - 3 * F0) - 15
    M3b = (3 * np.pi / np.sqrt(Q))*(10* F1 - 7 * F0) - 8
    Fn = 1
    return M1b, M2b, M3b , Fn


def calc_params_quarter_elliptical_b(a, t, c):
    s1 = a / t
    s2 = a / c
    Q = 1 + 1.464 * s1 ** 1.65

    C0 = 3.340 - 4.495 * s2 + 3.016 * s2 ** 2 - 0.7278 * s2 ** 3
    C1 = 0.2318 + 0.2261 * s2 - 1.658 * s2 ** 2 - 1.504 * s2 ** 3
    C2 = 22.95 - 100.9 * s2 + 152.2 * s2 ** 2 - 72.92 * s2 ** 3
    C3 = -39.16 + 194.1 * s2 -302.0 * s2 ** 2 +145.9 * s2 ** 3
    C4 = 30.80 - 142.9 * s2 +212.6 * s2 ** 2 -99.02 * s2 ** 3

    D0 = 2.831 -3.840 * s2 + 2.477 * s2 ** 2 - 0.511 * s2 ** 3
    D1= 4.600 - 20.498 * s2 +29.001 * s2 ** 2 - 13.226 * s2 ** 3
    D2 = -4.019 +15.057 * s2 - 12.624* s2 ** 2 +2.677 * s2 ** 3
    D3 = 9.682 -15.932 * s2 + -8.848 * s2 ** 2 +13.910 * s2 ** 3
    D4 = -1.141 -9.176 * s2 +30.228 * s2 ** 2 -19.195 * s2 ** 3

    F0 = (C0 + C1 * s1 + C2 * s1 ** 2 + C3 * s1 ** 3 + C4 * s1 ** 4)*s2
    F1 = (D0 + D1 * s1 + D2 * s1 ** 2 + D3 * s1 ** 3 + D4 * s1 ** 4)*s2

    M1b = (3* np.pi / np.sqrt(Q))* (5*F1 - 3*F0) - 8
    M2b = (15* np.pi / np.sqrt(Q))* (2*F0 - 3*F1) +15
    M3b = (3* np.pi / np.sqrt(Q))* (10*F1 - 7*F0) - 8
    Fn = 1
    return M1b, M2b, M3b , Fn

# ------More 2D geometries ------

def calc_params_radial_edge_disk(a, D):
    S = a/D
    M1 = (-0.04732 + 0.49586 * S - 1.94141 * S**2 +
          3.96175 * S **3 - 4.56109 *S ** 4 +2.83026 * S ** 5 -
          0.74080 *S **6) * np.exp(9.87969 * S)
    M2 = np.exp(-0.58602 + 8.48276 * S - 30.90993 * S**2 +
          112.21153 * S **3 - 280.25303 *S ** 4 +428.48183 * S ** 5 -
          356.66155 *S **6 + 125.34267 * S ** 7)
    M3 = np.exp(-1.09836 + 3.06605 * S+ 16.85709 * S**2 -
         48.14897* S **3 + 54.61627 *S ** 4 +6.91042 * S ** 5 -
          61.35817*S **6 + 36.1270 * S ** 7)
    Fn = 1
    return M1, M2, M3 , Fn

def calc_params_right_angle_corner(a, t):
    s= a/t
    M1 = (0.6643 -  12.7438 * s**1.5 + 397.8081 * s ** 3 -
          3285.181 * s ** 4.5 + 14162.587 * s ** 6 -
          30127.158 *s **7.5 + 258119.535 * s **9)
    M2 = (0.1117 + 3.857 * s**1.5 + 30127.158 * s ** 3 +
          285.4393 * s ** 4.5 - 647.6118 * s ** 6 +
           934.4538*s **7.5 - 596.8319 * s **9)
    M3 = 0
    Fn = 1
    return M1, M2 , M3, Fn

def calc_params_angular_corner(a, t, B):
    # Note: B is the angle in degrees in the PDF, needs conversion to radians for trig functions
    B_rad = math.radians(B)
    s= a/t
    M1 = (0.6643 - 12.7438*s **1.5 +397.8081*s **3 +
          3285.181 * s**4.5 + 14162.587 * s **6 -
          30127.158 * s **7.5 + 258119.535 * s **9)
    M2 = (0.1117 - 3.857*s **1.5 -30127.158*s **3 +
          285.4393 * s**4.5 -647.6118 * s **6 -
          934.4538* s **7.5 + 596.8319 * s **9)
    M3 = 0
    Fn = 1 + ((6/np.pi)*B_rad - 2)*(-0.0355 + 3.3324 * s**0.5 - 21.5999 * s +
                                    58.8513* s ** 1.5 - 81.6246 *s **2 + 56.9396 *s **2.5 - 15.8784 * s **3 )
    return M1, M2, M3,Fn


# --- Cylinder Geometries ---
def calc_params_cylinder_axisymmetric_loading(a, Ri, Ro):
    """Internal circumferential edge crack in a thick cylinder subjected to axisymmetric
loading (Ro/Ri=2.0)"""
    t = Ro - Ri
    S = a / t
    a = 1.033505
    A0 = -241397
    A1 = 15.34436
    A2 = 46.42214
    A3 = -22.49592
    A4 = -31.75198
    A5 = 26.94214

    Y0 = a + np.exp(A0 + A1* S + A2 *S **2 + A3 * S ** 3 + A4 * S ** 4 + A5 * S ** 5)
    Y1 = 1

    M1 = (2 * np.pi / np.sqrt(2))*((3*Y1) / t - Y0) - (24/5)
    M2 = 3
    M3 = (6 * np.pi/np.sqrt(2))*(Y0 - 2 *Y1/t) - (296/15)
    Fn = 1
    return M1, M2, M3 , Fn

def calc_params_cylinder_sysmetric_lodaing(a , Ri , Ro):
    """Two  internal symmetrical axial edge cracks in a thick cylinder subjected to
symmetrical loading (Ro/Ri=2.0) """
    t = Ro - Ri
    S = a / t

    if 0 <= S <= 0.1:
        Y0 = (1.11198 - 0.978998 * S + 360.49 * S **2  - 42949.2 * S ** 3 + 26.1945 *10**5 * S ** 4 - 9.5658 * 10 ** 7 * S **5 +
              2.19014 * 10**9 * S **6 - 3.1481 * 10 ** 10 * S ** 7 + 2.74822 * 10 ** 11 * S **8 -
              1.32888 * 10 ** 12 * S **9 + 2.72711 * 10 **12 * S ** 10)
        Y1 = 0.000291 + 0.66207* S + 0.224015 * S ** 2
        Y2 = 8.01761 * 10 **(-6) - 7.74379 * 10 ** (-4) * S  + 0.534838 * S**2
    elif 0.1 < S <= 0.8:
        Y0 = 1.071 + 0.424314 * S + 1.20826 * S ** 2 + 5.11629 * S ** 3 - 9.74362 * S ** 4 + 6.08975 * S ** 5
        Y1 = -0.009535 + 0.866583* S - 135905 * S **2 + 5.89469 * S **3 - 7.68059 * S **4 + 4.25993 * S **5
        Y2 = -0.007826 + 0.161374* S -0.63532* S **2 + 3.75368* S **3 - 4.85997 * S **4 + 2.85235 * S **5

    M1 = (6 * np.pi / np.sqrt(2)) * (-13*Y1 / S + 14 *Y2 / S**2 + 2 * Y0) - 48/5
    M2 = (105 * np.pi / np.sqrt(2)) * (3*Y1 / S - 3 *Y2 / S**2 -  Y0 / 2) + 21
    M3 = (12 * np.pi / np.sqrt(2)) * (- 22*Y1 / S + 21 *Y2 / S**2 + 4 * Y0) - 64/5
    Fn = 1
    return M1, M2, M3, Fn

def calc_params_cyclinder_external_axial_crack(a, Ri, Ro):
    """External axial edge crack in a thick cylinder (Ro/Ri=2.0)"""
    t = Ro - Ri
    S = a / t

    if 0 <= S <= 0.1:
        Y0 = (1.11201 + 1.67679 * S + 7.38413 * S **2  - 3543.83 * S ** 3 + 1.0534 *10**5 * S ** 4 - 7.33 * 10 ** 5 * S **5 -
              1.01865 * 10**6 * S **6 + 1.68865 * 10 ** 8 * S ** 7 - 6.52672 * 10 ** 8 * S **8)
        Y1 = 0.907986 * 10 **(-4) + 0.676241* S + 0.310302 * S ** 2
        Y2 = 8.69582 * 10 **(-6) - 9.8064 * 10 ** (-4) * S  + 0.54827 * S**2
    elif 0.1 < S <= 0.8:
        Y0 = (1.64 - 12.2614 * S + 121.488 * S ** 2 - 574.313 * S ** 3 + 1542.3 * S ** 4 - 2349.04 * S ** 5 +
              1895.84* S ** 6 - 628.97 * S ** 7)
        Y1 = 0.0243751+ 0.200288 * S + 3.42782 * S **2 -8.87021 * S **3 + 12.4676 * S **4 - 5.89425 * S **5
        Y2 = -0.00172167 + 0.0261316* S + 0.42169 * S **2 + 0.230129* S **3 + 0.342948 * S **4


    M1 = (6 * np.pi / np.sqrt(2)) * (-13 * Y1 / S + 14 * Y2 / S ** 2 + 2 * Y0) - 48 / 5
    M2 = (105 * np.pi / np.sqrt(2)) * (3 * Y1 / S - 3 * Y2 / S ** 2 - Y0 / 2) + 21
    M3 = (12 * np.pi / np.sqrt(2)) * (- 22 * Y1 / S + 21 * Y2 / S ** 2 + 4 * Y0) - 64 / 5
    Fn = 1
    return M1, M2, M3, Fn

def calc_params_Internal_circumferential_semi_elliptical_surface_crack_A(a , Ri, Ro , c ):
    """Internal circumferential semi-elliptical surface crack in a thick cylinder
(Ro/Ri=1.1) """
    t = Ro - Ri
    k = a/c
    r = a/t

    Q = 1 + 1.464 * (k)**(1.65)
    A0 = 1.1378 - 0.4259 * k +0.1299 * k**2
    A1 = -0.1223 + 1.502 * k - 0.8013 *k**2
    A2 = 2.0572 - 9.4342 * k + 13.8825 * k**2 - 6.5333 * k**3

    B0 = 0.5116 - 0.373*k +0.1129*k**2
    B1 = -0.3724 + 2.3922 * k - 3.3694 * k**2 + 1.5589 * k**3
    B2 = 1.3148 - 5.771 * k + 7.9406 * k**2 - 3.6193 * k**3

    Y0 = A0 + A1 *(r) + A2 *(t)**2
    Y1 = B0 + B1 * r + B2 *r**2

    M1a = (2 * np.pi / np.sqrt(2* Q)) * (2 * Y0 - 3 * Y1) - 24/5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (2 *Y1 - Y0) + 8/5
    return M1a, M2a, M3a


def calc_params_Internal_circumferential_semi_elliptical_surface_crack_B(a, Ri, Ro, c):
    """Internal circumferential semi-elliptical surface crack in a thick cylinder
    (Ro/Ri=1.1)
    RANGE OF APPLICATION: R0/Ri = 1.1,   0.1 = a/t = 0.8, and   0.2 = a/c = 1.0"""
    t = Ro - Ri
    k = a / c
    r = a / t

    Q = 1 + 1.464 * (k)**(1.65)
    C0 = 0.9242 + 0.6172 * r -0.1379 * r**2
    C1 = 0.5437 - 2.1302*r - 8.0279*r**2 - 11.8896*r**3 + 5.8708*r**4

    D0 = 0.7631 + 0.4891*r  - 0.1164*r**2
    D1 = 0.6287 - 3.88279*r + 15.5542*r**2 - 24.1589*r**3 + 12.6441*r**4

    Y0 = C0 * (k)**C1
    Y1 = D0 * (k)**D1

    M1b = (3 * np.pi / np.sqrt(Q)) * (5 * Y1 - 3 * Y0) - 24 / 5
    M2b = (15 * np.pi / np.sqrt(Q)) * (2 * Y0 - 3 * Y1) + 15
    M3b = (3 * np.pi / np.sqrt(Q)) * (10 * Y1 - 7 * Y0) - 8
    return M1b, M2b, M3b

# ------ Internal axial semi-elliptical surface crack ----
def calc_params_Internal_axial_semi_elliptical_surface_A1(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.12 - 0.207*k - 0.153* k**2 +1.305 * k**3 - 2.007 * k**4 +0.933 * k**5
    A1 = -0.111 + 7.205 * k - 36.455 * k**2 - 83.649 * k**3 + 89741 * k**4 - 35.219 * k**5
    A2 = 1.498  + 20.265 * k - 132.935 * k ** 2 +323.535 * k ** 3 - 343.920 * k ** 4 +131.532 * k ** 5
    A3 = -0.140 + 18.828*k - 85.243*k**2 + 118.941*k**3 - 52.084*k**4

    B0 = 0.687 - 0.377 * k + 3.617*k**2 - 10.671*k**3 + 12.482*k**4 - 5.015*k**5
    B1 = -0.163 - 1.496*k - 7.725*k**2 + 41.963*k**3 - 56.282*k**4 + 23.554*k**5
    B2 = 0.821 +7.481*k -33.313*k**2 +54.993*k**3 - 44.961*k**4 + 15.196*k**5
    B3 = -0.087 + 3.742*k - 20.172*k**2 +33.425*k**3 - 16.841*k**4

    Y0 = A0 + A1 * (r) + A2 * (r)**2 + A3 *(r)**3
    Y1 = B0 + B1 * r + B2 * r**2 + B3 *(r)**3


    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2* Y1) + 8 / 5
    return M1a, M2a, M3a

def calc_params_Internal_axial_semi_elliptical_surface_B1(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k)**(1.65)
    A0 = 5.923 - 20.55*k +36.937* k**2 -31.634 * k**3 +10.37 * k**4
    A1 = -3.607 + 11.686 * k - 14.138* k**2 + 9.935 * k**3 - 3.774 * k**4
    A2 = 19.14  - 72.902 * k - 112.643 * k**2 -86.904 * k**3 + 28.149 * k**4
    A3 = 9.586 -64.389*k + 151.449*k**2 - 144.822*k**3 + 48.124*k**4

    B0 = 0.687 - 1.821* k + 2.718*k**2 - 1.981*k**3 + 0.567*k**4
    B1 = -1.797- 9.399*k - 19.195*k**2 + 17.881*k**3 - 6.244*k**4
    B2 = 8.504 -42.608*k -87.828*k**2 -82.735*k**3 + 29.055*k**4
    B3 = -0.666 + 6.54*k - 21.603*k**2 +27.036*k**3 - 11.236*k**4

    Y0 = (A0 + A1 *(r) + A2 *(r)**2 + A3 *(r)**4) * t
    Y1 = (B0 + B1 * r + B2 * r ** 2 + B3 *(r)**4) *t


    M1b = (3 * np.pi / np.sqrt(Q)) * (2* Y0 - 5 * Y1) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (3* Y1 - Y0) + 15
    M3b= (3 * np.pi / np.sqrt(Q)) * (3*Y0 - 10* Y1) - 8
    return M1b, M2b, M3b

def calc_params_Internal_axial_semi_elliptical_surface_crack_A2(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.044 +0.07 *np.exp(-5.051*k)
    A1 = -0.111 + 0.665 * np.exp(-3.393*k)
    A2 = 1.498 + 1.161 * np.exp(-3.386*k)
    A3 = -0.140 +1.46 * np.exp(-4.165*k)

    B0 = 2.825 -2.16* np.exp(-0.035*k)
    B1 = -0.225 + 0.265 * np.exp(-5.574 * k)
    B2 = 0.307 + 0.753 * np.exp(-4.025 * k)
    B3 = 1.398 - 1.284 * np.exp(0.079 * k)

    Y0 = A0 + A1 * (r) + A2 * (r) ** 2 + A3 * (r) ** 4
    Y1 = B0 + B1 * r + B2 * r ** 2 + B3 * (r) ** 3

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2 * Y1) + 8 / 5
    return M1a, M2a, M3a

def calc_params_Internal_axial_semi_elliptical_surface_B2(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k)**(1.65)
    A0 = 0.972 + 5.163 * np.exp(-5.061 * k + 1.568 * k**2)
    A1 = -0.199 - 10.239 * np.exp(-46.053* k - 4.009*k**2)
    A2 = 0.119 +8.784 * np.exp(-4.081 * k + 1.092*k**2)
    A3 = -0.104 + 28.33 * np.exp(-9.959*k - 9817*k**2)

    B0 = 1.033 - 4.842 * k +9.708 * k**2 - 8.397 * k**3 + 2.690 * k**4
    B1 = - 3.448 + 24.231 * k - 50.221 * k**2 + 42.498 * k**3 - 13.099 * k**4
    B2 = 6.535 - 30.622 *k + 45.644 *k**2 - 25.05 * k**3 + 3.636 * k**4
    B3 = 2.243 - 21.677 *k + 65.546 *k**2 - 76.555 * k**3 + 30.433 * k**4

    Y0 = (A0 + A1 *(r) + A2 *(r)**2 + A3 *(r)**4) * t
    Y1 = (B0 + B1 * r + B2 * r ** 2 + B3 *(r)**4) *t


    M1b = (3 * np.pi / np.sqrt(Q)) * (2* Y0 - 5 * Y1) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (3* Y1 - Y0) + 15
    M3b= (3 * np.pi / np.sqrt(Q)) * (3*Y0 - 10* Y1) - 8
    return M1b, M2b, M3b

def calc_params_Internal_axial_semi_elliptical_surface_crack_A3(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.25)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.010 +0.0998 *np.exp(-13.15*k)
    A1 = -0.055 + 0.366 * np.exp(-31.17*k)
    A2 = -0.057 + 3.269 * np.exp(-3.859*k)
    A3 = -0.149 +0.061 * np.exp(1.354*k)

    B0 = 6.594 -5.944* np.exp(-0.012*k)
    B1 = -0.136 + 0.436 * np.exp(-8.663 * k)
    B2 = 0.269 + 0.787 * np.exp(-4.562 * k)
    B3 = 1.552 - 1.583 * np.exp(0.0434 * k)

    Y0 = A0 + A1 * (r) + A2 * (r) ** 2 + A3 * (r) ** 4
    Y1 = B0 + B1 * r + B2 * r ** 2 + B3 * (r) ** 3

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2 * Y1) + 8 / 5
    return M1a, M2a, M3a

def calc_params_Internal_axial_semi_elliptical_surface_B3(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.25)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k)**(1.65)
    A0 = 5.566 -19.583*k + 37.335 * k**2 - 33.705 * k**3 + 11.507 * k**4
    A1 = -1.75 + 9.514 * k - 16.618 * k**2 + 10.44 *k**3 - 1.616 * k**4
    A2 = 12.497 -49.067 * k +72.59 *k**2 - 45.216 * k**3 + 9.55 * k**4
    A3 = 3.468 - 29.49 * k + 83.789 * k**2 - 93.289 *k**3 +35.507 * k**4

    B0 = 0.486 - 0.879*k + 1.161 * k**2 - 0.793 * k**3 + 0.212 * k**4
    B1 = -.033 + 2.626 *k -3.412 *k**2 +0.999 *k**3 +0.333 *k**4
    B2 = 4.116 - 15.985 *k +22.358 *k**2 - 12.235 *k**3 +1.826 *k**4
    B3 = 0.569 - 6.605 *k +21.548*k**2 - 26.37 * k**3 + 10.853 *k**4

    Y0 = (A0 + A1 *(r) + A2 *(r)**2 + A3 *(r)**4) * t
    Y1 = (B0 + B1 * r + B2 * r ** 2 + B3 *(r)**4) *t


    M1b = (3 * np.pi / np.sqrt(Q)) * (2* Y0 - 5 * Y1) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (3* Y1 - Y0) + 15
    M3b= (3 * np.pi / np.sqrt(Q)) * (3*Y0 - 10* Y1) - 8
    return M1b, M2b, M3b

def calc_params_Internal_axial_semi_elliptical_surface_crack_A4(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.1)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.1449 - 0.6699 *k + 1.0464 *k**2 - 0.5202 * k**3
    A1 = 3.84 - 10.531 *k + 6.931 *k**2
    A2 = -8.519 + 20.456 *k - 13.027 * k**2 + (0.061 + k**(0.983))**(-1)

    B0 = 2.825 - 2.16* np.exp(-0.035*k)
    B1 = -0.225 + 0.265 * np.exp(-5.574 * k)
    B2 = -6.251 + 13.282 *k - 8.097*k**2 +(0.090 + k**(0.92))**(-1)

    Y0 = A0 + A1 * (r)**2 + A2 * (r)**4
    Y1 = B0 + B1 * r**2 + B2 * r**4

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2 * Y1) + 8 / 5
    return M1a, M2a, M3a

def calc_params_Internal_axial_semi_elliptical_surface_B4(a , Ri, Ro, c):
    """Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.1)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k)**(1.65)
    A0 = 1.2959 - 0.2935 *k + 0.1203 *k**2
    A1 = 0.1256 + 27.96 *k - 143.547 *k**2 + 293.879 *k**3 - 270.492*k**4 +92.502 * k**5
    A2 = -2.065 + 1.15 *k +(0.2 + k**(1.05))**(-1)

    B0 = 1.2959 - 0.8104 *k + 0.4901*k**2
    B1 = 0.3311 + 15.433*k - 81.361 *k**2 + 167.357 *k**3 - 153.789 *k**4 + 52.309 *k**5
    B2 = -1.879 + 1.087 *k +(0.299 + k**(1.05))**(-1)

    Y0 = (A0 + A1 *(r)**2 + A2 *(r)**4) * np.sqrt(t)
    Y1 = (B0 + B1 * r**2 + B2 * r**4) *np.sqrt(t)

    M1b = (3 * np.pi / np.sqrt(Q)) * (5* Y0 - 3 * Y0) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (2* Y0 - Y1*1) + 15
    M3b= (3 * np.pi / np.sqrt(Q)) * (10*Y1 - 7* Y0) - 8
    return M1b, M2b, M3b

# ------ External axial semi-elliptical surface crack  ----

def calc_params_External_axial_semi_elliptical_surface_crack_A1(a, Ri, Ro, c):
    """External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = -0.98463 + 0.10409*np.exp( 11.93568*k - 44.74122 *k**2 + 53.45540 *k**3 - 21.48712 *k**4)
    A1 = 0.02208 - 0.04469*np.exp( 35.69496*k - 138.51103 *k**2 + 185.587345 *k**3 - 85.1922 *k**4)
    A2 = 0.41663 + 0.41917*np.exp( 22.34798*k - 97.48907 *k**2 + 118.30990 *k**3 - 55.88622 *k**4)
    A3 = -0.07482 + 17.78423 *np.exp(-23.84462 *k + 71.77065 *k**2 - 118.12933 *k**3 + 63.64254 *k**4)

    B0 = 0.71344 + 0.00525 *np.exp(25.42681*k - 82.30859 *k**2 + 39.63312 *k**3 +16.09569 *k**4)
    B1 = 0.02433 - 0.08062 *np.exp(24.45619*k - 103.67649 *k**2 + 158.27997 *k**3 - 87.15246 *k**4)
    B2 = 0.12875 + 0.46420 *np.exp(14.79057*k - 66.68409 *k**2 + 103.18837 *k**3 - 58.96618 *k**4)
    B3 = 1.00553 - 8.68986 *k - 35.59049 *k**2 - 85.96909 *k**3 +118.96622 *k**4 - 84.66299*k**5 + 23.75335*k**6

    Y0 = A0 + A1 * (r) + A2 * (r) **2 +A3 * (r ** 4)
    Y1 = B0 + B1 * (r) + B2 * (r) **2 +B3 * (r ** 4)

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2 * Y1) + 8 / 5
    return M1a, M2a, M3a


def calc_params_External_axial_semi_elliptical_surface_B1(a, Ri, Ro, c):
    """External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.40290*(1-np.exp(-6.93070*k + 21.48633*k**2 - 36.14294 *k**3 + 28.68609 *k**4 - 8.80402 *k**5))
    A1 = -15.12461*k*(1 - 1.17520*k)*np.exp(-3.64659*k - 5.78270*k**2 + 13.55459 *k**3 - 6.78266*k**4)
    A2 = 1.11589*(1-np.exp(-0.60488*k - 9.42291*k**2 + 17.10918 *k**3 - 7.51091 *k**4))
    A3 = 55.90204*k*(1 - 1.17520*k)*np.exp(-10.21823*k +8.20568*k**2 - 7.52675 *k**3 + 2.66400*k**4)
    A4 = -16.95222*k*(1 - 0.88925*k)*np.exp(-9.87203*k + 19.30584*k**2 - 26.66380 *k**3 + 14.35426*k**4)

    B0 = 0.20478 *(1 - np.exp(-11.38873*k + 28.07640 *k**2 - 30.62707 *k**3 + 9.86369 *k**4))
    B1 = -9.73349*k*(1 - 1.09108*k)*np.exp(-4.22628*k - 4.99914*k**2 + 10.82767 *k**3 - 4.84826*k**4)
    B2 = 14.67302*k*(1 - 0.90366*k)*np.exp(-5.27930*k + 1.71158*k**2 +1.33890*k**3)

    Y0 = A0 + A1*r + A2 *r**2 +A3 *r**4 + A4 *r**5
    Y1 = B0 + B1*r + B2 *r**2

    M1b = (3 * np.pi / np.sqrt(Q)) * (2* Y0 - 5 * Y1) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (3 * Y1 - Y0) + 15
    M3b = (3 * np.pi / np.sqrt(Q)) * (3 * Y0 - 10 * Y1) - 8
    return M1b, M2b, M3b

def calc_params_External_axial_semi_elliptical_surface_crack_A2(a, Ri, Ro, c):
    """External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = -0.98463 + 0.10409*np.exp( 11.93568*k - 44.74122 *k**2 + 53.45540 *k**3 - 21.48712 *k**4)
    A1 = 0.02208 - 0.04469*np.exp( 35.69496*k - 138.51103 *k**2 + 185.587345 *k**3 - 85.1922 *k**4)
    A2 = 0.41663 + 0.41917*np.exp( 22.34798*k - 97.48907 *k**2 + 118.30990 *k**3 - 55.88622 *k**4)
    A3 = -0.07482 + 17.78423 *np.exp(-23.84462 *k + 71.77065 *k**2 - 118.12933 *k**3 + 63.64254 *k**4)

    B0 = 0.71344 + 0.00525 *np.exp(25.42681*k - 82.30859 *k**2 + 39.63312 *k**3 +16.09569 *k**4)
    B1 = 0.02433 - 0.08062 *np.exp(24.45619*k - 103.67649 *k**2 + 158.27997 *k**3 - 87.15246 *k**4)
    B2 = 0.12875 + 0.46420 *np.exp(14.79057*k - 66.68409 *k**2 + 103.18837 *k**3 - 58.96618 *k**4)
    B3 = 1.00553 - 8.68986 *k - 35.59049 *k**2 - 85.96909 *k**3 +118.96622 *k**4 - 84.66299*k**5 + 23.75335*k**6

    Y0 = A0 + A1 * (r) + A2 * (r) **2 +A3 * (r ** 4)
    Y1 = B0 + B1 * (r) + B2 * (r) **2 +B3 * (r ** 4)

    M1a = (2 * np.pi / np.sqrt(2 * Q)) * (- Y0 + 3 * Y1) - 24 / 5
    M2a = 3
    M3a = (6 * np.pi / np.sqrt(2 * Q)) * (Y0 - 2 * Y1) + 8 / 5
    return M1a, M2a, M3a


def calc_params_External_axial_semi_elliptical_surface_B2(a, Ri, Ro, c):
    """External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)"""
    t = Ro - Ri
    k = a / c
    r = a / t
    Q = 1 + 1.464 * (k) ** (1.65)
    A0 = 1.40290*(1-np.exp(-6.93070*k + 21.48633*k**2 - 36.14294 *k**3 + 28.68609 *k**4 - 8.80402 *k**5))
    A1 = -15.12461*k*(1 - 1.17520*k)*np.exp(-3.64659*k - 5.78270*k**2 + 13.55459 *k**3 - 6.78266*k**4)
    A2 = 1.11589*(1-np.exp(-0.60488*k - 9.42291*k**2 + 17.10918 *k**3 - 7.51091 *k**4))
    A3 = 55.90204*k*(1 - 1.17520*k)*np.exp(-10.21823*k +8.20568*k**2 - 7.52675 *k**3 + 2.66400*k**4)
    A4 = -16.95222*k*(1 - 0.88925*k)*np.exp(-9.87203*k + 19.30584*k**2 - 26.66380 *k**3 + 14.35426*k**4)

    B0 = 0.20478 *(1 - np.exp(-11.38873*k + 28.07640 *k**2 - 30.62707 *k**3 + 9.86369 *k**4))
    B1 = -9.73349*k*(1 - 1.09108*k)*np.exp(-4.22628*k - 4.99914*k**2 + 10.82767 *k**3 - 4.84826*k**4)
    B2 = 14.67302*k*(1 - 0.90366*k)*np.exp(-5.27930*k + 1.71158*k**2 +1.33890*k**3)

    Y0 = A0 + A1*r + A2 *r**2 +A3 *r**4 + A4 *r**5
    Y1 = B0 + B1*r + B2 *r**2

    M1b = (3 * np.pi / np.sqrt(Q)) * (2* Y0 - 5 * Y1) - 8
    M2b = (15 * np.pi / np.sqrt(Q)) * (3 * Y1 - Y0) + 15
    M3b = (3 * np.pi / np.sqrt(Q)) * (3 * Y0 - 10 * Y1) - 8
    return M1b, M2b, M3b

# some geometries are still remaining add it soon.

# --- Master Geometry Dictionary ---
GEOMETRIES = {
    "Through Crack in Infinite Plate": {
        "type": "1D", "inputs": {"a": "Half Crack Length in(mm)"}, "image": geometries_images.get_geometry_image("Through Crack in Infinite Plate"),
        "calc_func": calc_params_infinite_plate, "range_of_application": "Infinite Plate (a/w -> 0)"
    },
    "Center Crack in Finite Plate": {
        "type": "1D", "inputs": {"a": "Half Crack Length in(mm)", "w": "Plate Width in(mm)"},
        "image": geometries_images.get_geometry_image("Center Crack in Finite Plate"),
        "calc_func": calc_params_center_crack_finite_width, "range_of_application": "0 < 2a/w < 0.95"
    },
    "Edge Crack in Semi-Infinite Plate": {
        "type": "1D", "inputs": {"a": "Crack Depth (in mm)"}, "image": "geometries/Edge_Crack_in_Semi_Infinite_Plate.png",
        "calc_func": calc_params_semi_infinite_edge, "range_of_application": "Semi-Infinite Plate (a/w -> 0)"
    },
    "Edge Crack in Finite Plate": {
        "type": "1D", "inputs": {"a": "Crack Depth (in mm)", "w": "Plate Width (in mm)"}, "image": r"geometries/Edge_Crack_in_Finite_Plate.png",
        "calc_func": calc_params_edge_crack_finite_width, "range_of_application": "0 < a/w < 0.8"
    },
    "Symmetrical Double Edge Cracks": {
        "type": "1D", "inputs": {"a": "Crack Depth (in mm)", "w": "Plate Width (in mm)"}, "image": r"geometries/Symmetrical_Double_Edge_Cracks.png",
        "calc_func": calc_params_double_edge_crack, "range_of_application": "0 < a/w < 0.8"
    },
    "Embedded Penny-Shaped Crack": {
        "type": "2D", "inputs": {"a": "Crack Radius"}, "image": r"geometries/Embedded_Penny_Shaped_Crack.png",
        "calc_func_a": calc_params_penny_crack, "range_of_application": "Infinite Body (Point A and B are equivalent)"
    },
    "Shallow Semi-Elliptical Crack (a/c<=1)": {
        "type": "2D", "inputs": {"a": "Crack Depth (in mm)", "c": "Half Surface Length (in mm)", "t": "Plate Thickness (in mm)"},
        "image": r"geometries/Shallow_Semi_Elliptical_Crack.png", "calc_func_a": calc_params_shallow_semi_elliptical_a,
        "calc_func_b": calc_params_shallow_semi_elliptical_b,
        "range_of_application": "0 <= a/t <= 1.0; 0.2 <= a/c <= 1.0"
    },
    "Deep Semi-Elliptical Crack (a/c>1)": {
        "type": "2D", "inputs": {"a": "Crack Depth (in mm)", "c": "Half Surface Length (in mm)", "t": "Plate Thickness (in mm)"},
        "image": r"geometries/Deep_Semi_Elliptical_Crack.png", "calc_func_a": calc_params_deep_semi_elliptical_a,
        "calc_func_b": calc_params_deep_semi_elliptical_b,
        "range_of_application": "0 <= a/t <= 0.8; 1.0 < a/c <= 4.0"
    },
    "Quarter-Elliptical Corner Crack": {
        "type": "2D", "inputs": {"a": "Crack Depth (in mm)", "c": "Surface Length (in mm)", "t": "Plate Thickness (in mm)"},
        "image": r"geometries/Quarter_Elliptical_Corner_Crack.png", "calc_func_a": calc_params_quarter_elliptical_a,
        "calc_func_b": calc_params_quarter_elliptical_b,
        "range_of_application": "0.2 <= a/t <= 0.8; 0.2 <= a/c <= 2.0"
    },
    "Radial Edge Crack in Circular Disk": {
        "type": "Specialized 2D", "inputs": {"a": "Crack Depth (in mm)", "R": "Disk Radius (in mm)"},
        "image": r"geometries/Radial_Edge_Crack_in_Circular_Disk.png",
        "calc_func": calc_params_radial_edge_disk, "range_of_application": "0 < a/R <= 0.8"
    },
    "Edge Crack with Right-Angle Corner": {
        "type": "Specialized 2D", "inputs": {"a": "Crack Depth (in mm)", "w": "Plate Width (in mm)"},
        "image": r"geometries/Edge_Crack_with_Right_Angle_Corner.png",
        "calc_func": calc_params_right_angle_corner, "range_of_application": "0 < a/w <= 0.5"
    },
    "Edge Crack with Angular Corner": {
        "type": "Specialized 2D", "inputs": {"a": "Crack Depth (in mm)", "w": "Plate Width (in mm)",
                                             "B": "Corner Angle (°)"}, "image": r"geometries/Edge_Crack_with_Angular_Corner.png",
        "calc_func": calc_params_angular_corner, "range_of_application": "0 < a/w <= 0.2; 0 <= B <= 135°"
    },
    " Internal circumferential edge crack in thick Cylinder subjected to axisymmetric loading ": {
        "type": "Cylinder", "inputs": {"a": "Crack Depth (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": r"geometries/Internal_circumferential_edge_crack in_thick_Cylinder_subjected_to_axisymmetric_loading.png",
        "calc_func": calc_params_cylinder_axisymmetric_loading,
        "range_of_application": "Ro/Ri=2.0 and  0 = a/t = 0.8"
    },
    "Two internal symmetrical axial edge cracks in a thick cylinder subjected to symmetrical loading ": {
        "type": "Cylinder", "inputs": {"a": "Crack Depth", "Ri": "Inner Radius", "Ro": "Outer Radius"},
        "image": r"geometries/Two_internal_symmetrical_axial_edge_cracks_in_a_thick_cylinder_subjected_to_symmetrical_loading.png", "calc_func": calc_params_cylinder_sysmetric_lodaing,
        "range_of_application": " R0/Ri = 2.0  and  0.1 = s = 0.8 "
    },
    "External axial edge crack in a thick cylinder ": {
        "type": "Cylinder", "inputs": {"a": "Crack Depth", "Ri": "Inner Radius", "Ro": "Outer Radius"},
        "image": r"geometries/External_axial_edge_crack_in_a_thick_cylinder.png", "calc_func": calc_params_cyclinder_external_axial_crack,
        "range_of_application": " R0/Ri = 2.0  and  0.1 = s = 0.8 "
    },
    "Internal circumferential semi-elliptical surface crack in a thick cylinder ": {
        "type": "Cylinder-2D", "inputs": {"a": "Crack Depth (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/Internal_circumferential_semi-elliptical_surface crack_in_a_thick_cylinder.png", "calc_func_A": calc_params_Internal_circumferential_semi_elliptical_surface_crack_A,
        "calc_func_B":calc_params_Internal_circumferential_semi_elliptical_surface_crack_B,
        "range_of_application": " R0/Ri = 1.1,   0.1 = a/t = 0.8, and   0.2 = a/c = 1.0"
    },
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0) ": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/Internal_axial semi_elliptical surface_crack_in_a thick_cylinder.png", "calc_func_a": calc_params_Internal_axial_semi_elliptical_surface_A1,
        "calc_func_b": calc_params_Internal_axial_semi_elliptical_surface_B1,
        "range_of_application": " R0/Ri = 2.0, 0 = a/t = 0.8, a/c = 0 and  0.2 = a/c = 1.0"
    },
    "Internal axial semi-elliptical surface crack in a thick cylinder(Ro/Ri=1.5) ": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/Internal_axial semi_elliptical surface_crack_in_a thick_cylinder.png", "calc_func_a": calc_params_Internal_axial_semi_elliptical_surface_crack_A2,
        "calc_func_b": calc_params_Internal_axial_semi_elliptical_surface_B2,
        "range_of_application": "R0/Ri = 1.5,  0 = a/t = 0.8, a/c = 0 and  0.2 = a/c = 1.0 "
    },
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.25) ": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/Internal_axial semi_elliptical surface_crack_in_a thick_cylinder.png", "calc_func_a": calc_params_Internal_axial_semi_elliptical_surface_crack_A3,
        "calc_func_b": calc_params_Internal_axial_semi_elliptical_surface_B3,
        "range_of_application": " R0/Ri = 1.25, 0 = a/t = 0.8, and a/c = 0 and 0.2 = a/c = 1.0"
    },
    "Internal axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.1) ": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/Internal_axial semi_elliptical surface_crack_in_a thick_cylinder.png", "calc_func_a": calc_params_Internal_axial_semi_elliptical_surface_crack_A4,
        "calc_func_b": calc_params_Internal_axial_semi_elliptical_surface_B4,
        "range_of_application": " R0/Ri = 1.1, 0 = a/t = 0.8, and a/c = 0 and 0.2 = a/c = 1.0"
    },
    " External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=2.0) ": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder.png", "calc_func_a": calc_params_External_axial_semi_elliptical_surface_crack_A1,
        "calc_func_b": calc_params_External_axial_semi_elliptical_surface_B1,
        "range_of_application": "R0/Ri = 2.0, 0 = a/t = 1.0, a/c = 0 and 0.2 = a/c = 1.0 "
    },
    "External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.5)": {
        "type": "Cylinder-2D",
        "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
        "image": "geometries/External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder.png", "calc_func_a": calc_params_External_axial_semi_elliptical_surface_crack_A2,
        "calc_func_b": calc_params_External_axial_semi_elliptical_surface_B2,
        "range_of_application": "R0/Ri = 1.5, 0 = a/t = 1.0, a/c = 0 and 0.2 = a/c = 1.0"
    },
    # "External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.25)": {
    #     "type": "Cylinder-2D",
    #     "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
    #     "image": "geometries/External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder.png", "calc_func_a": calc_params_External_axial_semi_elliptical_surface_crack_A3,
    #     "calc_func_b": calc_params_External_axial_semi_elliptical_surface_B3,
    #     "range_of_application": "R0/Ri = 1.25, 0 = a/t = 1.0, a/c = 0 and 0.2 = a/c = 1.0 "
    # },
    # "External axial semi-elliptical surface crack in a thick cylinder (Ro/Ri=1.1)": {
    #     "type": "Cylinder-2D",
    #     "inputs": {"a": "Crack Depth", "c": "Half Crack Length (in mm)", "Ri": "Inner Radius (in mm)", "Ro": "Outer Radius (in mm)"},
    #     "image": "geometries/External_axial_semi_elliptical_surface_crack_in_a_thick_cylinder.png", "calc_func_a": calc_params_External_axial_semi_elliptical_surface_crack_A4,
    #     "calc_func_b": calc_params_External_axial_semi_elliptical_surface_B4,
    #     "range_of_application": " R0/Ri = 1.1,  0 = a/t = 1.0,  and  0 = a/c = 1.0  "
    # },
}

dpg.create_context()

with dpg.texture_registry(show=False):
    # Add default texture first
    default_img = Image.new('RGBA', (200, 150), (100, 100, 100, 255))  # Gray default
    default_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "geometries", "default.png")
    default_img.save(default_path)
    with Image.open(default_path) as img:
        img_rgba = img.convert("RGBA")
        width, height = img.size
        texture_data = np.array(img_rgba, dtype=np.float32) / 255.0
        dpg.add_static_texture(width, height, texture_data.ravel(), tag="img_default")

    # Original loop for other images
    for name, data in GEOMETRIES.items():
        try:
            original_path = data["image"]
            base_dir = os.path.dirname(os.path.abspath(__file__))
            image_path = os.path.join(base_dir, original_path.replace("\\", "/"))  # Normalize path

            print(f"Attempting to load image: {image_path}")  # Debug print

            if not os.path.exists(image_path):
                print(f"Image not found: {image_path}. Creating dummy.")
                os.makedirs(os.path.dirname(image_path), exist_ok=True)
                dummy_img = Image.new('RGBA', (200, 150), (70, 70, 80, 255))
                dummy_img.save(image_path)

            with Image.open(image_path) as img:
                img_rgba = img.convert("RGBA")
                width, height = img.size
                texture_data = np.array(img_rgba, dtype=np.float32) / 255.0
                dpg.add_static_texture(width, height, texture_data.ravel(), tag=f"img_{name}")
                print(f"Successfully loaded texture for '{name}'")  # Debug print
        except Exception as e:
            print(f"Error loading image for '{name}': {e}")

def configure_main_window(geom_name):
    dpg.set_value("selected_geometry_name", geom_name)
    dpg.set_value("geometry_display_name", f"Selected: {geom_name}")
    dpg.set_value("app_range_text", f"Range of Application: {GEOMETRIES[geom_name]['range_of_application']}")

    if dpg.does_item_exist("dynamic_inputs"):
        dpg.delete_item("dynamic_inputs", children_only=True)

    # Show point selector for any 2D-like geometry
    if "2D" in GEOMETRIES[geom_name]["type"]:
        dpg.show_item("2d_point_selector")
    else:
        dpg.hide_item("2d_point_selector")

    inputs = GEOMETRIES[geom_name]["inputs"]
    for tag, label in inputs.items():
        with dpg.group(horizontal=True, parent="dynamic_inputs"):
            dpg.add_text(f"{label}:")
            dpg.add_input_float(tag=f"input_{tag}", default_value=1.0, width=120)
    texture_tag = f"img_{geom_name}"
    if not dpg.does_item_exist(texture_tag):
        print(f"Warning: Texture {texture_tag} not found. Using default.")
        texture_tag = "img_default"  # Fallback texture
    dpg.set_value("image", texture_tag)
    print(f"Switched image to {texture_tag}")  # Debug print

def select_geometry_and_open_main(sender, app_data, user_data):
    """Callback for the final geometry selection. Opens the main window."""
    configure_main_window(user_data)
    dpg.hide_item("setup_window")
    dpg.show_item("main_window")

def reset_to_type_selection():
    """Clears the specific geometry list and shows the initial type selection."""
    dpg.delete_item("selection_group", children_only=True)


    dpg.add_button(label="1D Geometries", width=400, height=35, user_data="1D", callback=open_geometry_selection,
                   parent="selection_group")
    dpg.add_button(label="2D Geometries", width=400, height=35, user_data="2D", callback=open_geometry_selection,
                   parent="selection_group")
    dpg.add_button(label="Cylinder Geometries", width=400, height=35, user_data="Cylinder",
                   callback=open_geometry_selection, parent="selection_group")

    dpg.configure_item("setup_window", label="Select Geometry Type")

def open_geometry_selection(sender, app_data, user_data):
    """Reconfigures the setup window to show specific geometries."""
    geom_type_base = user_data
    dpg.set_value("stored_geom_type", geom_type_base)

    dpg.delete_item("selection_group", children_only=True)

    # Special handling for Cylinder to include both 1D and 2D types
    if geom_type_base == "Cylinder":
        geom_list = [name for name, data in GEOMETRIES.items() if "Cylinder" in data["type"]]
    else:
        geom_list = [name for name, data in GEOMETRIES.items() if data["type"] == geom_type_base]

    for name in geom_list:
        dpg.add_button(label=name, width=600, height=30, user_data=name,
                       callback=select_geometry_and_open_main, parent="selection_group")

    dpg.add_spacer(height=15, parent="selection_group")
    dpg.add_button(label="« Back to Type Selection", width=600, height=25, callback=reset_to_type_selection,
                   parent="selection_group")
    dpg.configure_item("setup_window", label=f"Select a {geom_type_base} Geometry")
def go_back_to_geometry_selection():
    """Hides the main window and shows the specific geometry selection again."""
    dpg.hide_item("main_window")

    last_geom_type = dpg.get_value("stored_geom_type")
    open_geometry_selection(None, None, last_geom_type)

    dpg.show_item("setup_window")
def run_calculation():
    geom_name = dpg.get_value("selected_geometry_name")
    if not geom_name:
        dpg.set_value("result_text", "Error: No geometry selected.")
        return

    geom_info = GEOMETRIES[geom_name]

    try:
        inputs = geom_info["inputs"]
        input_values = {tag: dpg.get_value(f"input_{tag}") for tag in inputs}
        x_val = dpg.get_value("input_x")

        if "Cylinder" in geom_info["type"]:
            if input_values['Ri'] >= input_values['Ro']:
                dpg.set_value("result_text", "Error: Outer Radius (Ro) must be greater than Inner Radius (Ri).")
                return

        if 'a' not in input_values:
            dpg.set_value("result_text", "Error: Geometry requires 'a' value for plotting.")
            return
        a = input_values['a']
        if a <= 0:
            dpg.set_value("result_text", "Error: 'a' must be positive.")
            return
    except Exception as e:
        dpg.set_value("result_text", f"Error reading inputs: {e}")
        return

    calc_func = None
    if "2D" in geom_info["type"]:  # Catches both "2D" and "Cylinder-2D"
        analysis_point = dpg.get_value("2d_point_radio")
        if analysis_point == "Point A (Deepest)":
            calc_func = geom_info.get("calc_func_a")
        else:
            calc_func = geom_info.get("calc_func_b")
    else:
        calc_func = geom_info.get("calc_func")

    if not calc_func:
        dpg.set_value("result_text", f"Error: No calculation function for selected point.")
        dpg.set_value("m1_result", "M1 = N/A")
        dpg.set_value("m2_result", "M2 = N/A")
        dpg.set_value("m3_result", "M3 = N/A")
        return

    M1, M2, M3  , Fn= calc_func(**input_values)
    dpg.set_value("m1_result", f"M1 = {M1:.4f}")
    dpg.set_value("m2_result", f"M2 = {M2:.4f}")
    dpg.set_value("m3_result", f"M3 = {M3:.4f}")

    result_m = weight_function_calculator(M1, M2, M3, a, x_val, Fn)
    dpg.set_value("result_text", f"Result for x = {x_val:.2f}:  m(x,a) = {result_m:.4f}")

    x_points = np.linspace(0, a * 0.999, 20)
    y_points = [weight_function_calculator(M1, M2, M3, a, x , Fn) for x in x_points]

    dpg.set_value("plot_series", [list(x_points), y_points])
    dpg.set_value("scatter_series", [list(x_points), y_points])
    dpg.fit_axis_data("x_axis")
    dpg.fit_axis_data("y_axis")



with dpg.window(tag="main_window", label="Weight Function Calculator", show=False , width = 1290):
    dpg.add_text("", tag="selected_geometry_name", show=False)
    dpg.add_text("", tag="stored_geom_type", show=False)

    with dpg.group(horizontal=True):
        with dpg.group(width=380):
            dpg.add_button(label="« Back to Geometry Selection", width=-1, height=25,
                           callback=go_back_to_geometry_selection)
            dpg.add_spacer(height=5)
            dpg.add_text("", tag="geometry_display_name", wrap=370)
            dpg.add_text("", tag="app_range_text", color=[255, 255, 0])
            dpg.add_spacer(height=5)

            with dpg.group(tag="2d_point_selector", show=False):
                dpg.add_text("Select Analysis Point:")
                dpg.add_radio_button(["Point A (Deepest)", "Point B (Surface)"], tag="2d_point_radio",
                                     default_value="Point A (Deepest)", horizontal=True)

            dpg.add_spacer(height=5)
            dpg.add_text("1. Enter Parameters")
            dpg.add_group(tag="dynamic_inputs")
            dpg.add_spacer(height=10)
            dpg.add_text("2. Single Value Calculation")
            with dpg.group(horizontal=True):
                dpg.add_text("Value for x:")
                dpg.add_input_float(tag="input_x", default_value=0.5, width=120)
            dpg.add_spacer(height=20)
            dpg.add_button(label="Calculate", callback=run_calculation, width=-1, height=30)
        dpg.add_spacer(width= 420)
        with dpg.group():
            dpg.add_text("Geometry Visualization")
            dpg.add_image(f"img_{next(iter(GEOMETRIES))}", tag = "image", width=250, height=180)

    dpg.add_separator()
    dpg.add_text("Results")
    with dpg.group(horizontal=True):
        dpg.add_text("", tag="m1_result", color=[150, 255, 150])
        dpg.add_text("", tag="m2_result", color=[150, 255, 150])
        dpg.add_text("", tag="m3_result", color=[150, 255, 150])
    dpg.add_text("", tag="result_text")
    dpg.add_spacer(height=10)
    with dpg.plot(label="Graph of m(x,a) vs x", height=250, width=-1):
        dpg.add_plot_legend()
        dpg.add_plot_axis(dpg.mvXAxis, label="x (distance from crack mouth)", tag="x_axis")
        dpg.add_plot_axis(dpg.mvYAxis, label="m(x,a)", tag="y_axis")
        dpg.add_line_series([], [], label="m(x,a)", parent="y_axis", tag="plot_series")
        dpg.add_scatter_series([], [], parent="y_axis", tag="scatter_series")

with dpg.window(tag="setup_window", label="Select Geometry Type", modal=True, show=True,width = 1290, height= 640,  no_close=True):

        dpg.add_spacer(height=260)
        with dpg.group(horizontal=True):
            dpg.add_spacer(width=299)
            dpg.add_text("Which type of geometry do you want to analyze?")
        dpg.add_spacer(height = 10)
        with dpg.group(horizontal=True):
            dpg.add_spacer(width=250)

            with dpg.group(tag="selection_group"):
                with dpg.group(horizontal=True):
                    dpg.add_button(label="1D Geometries", width=200, height=35, user_data="1D", callback=open_geometry_selection)
                    dpg.add_button(label="2D Geometries (Plates)", width=200, height=35, user_data="2D",
                                   callback=open_geometry_selection)
                    dpg.add_button(label="Cylinder Geometries", width=200, height=35, user_data="Cylinder",
                                   callback=open_geometry_selection)

# --- Viewport and Application Start ---
dpg.create_viewport(title='Weight Function Calculator', width=1000, height=1000)
dpg.setup_dearpygui()
dpg.show_viewport()
dpg.start_dearpygui()
dpg.destroy_context()


# dpg.add_image(f"img_{next(iter(GEOMETRIES))}", tag="image", width=250, height=180)


















