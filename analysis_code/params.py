g=9.81
m=240.0; frontfrac=0.46; mu_b=0.85; ay=0.6; ltr=1.8
Fz_s=m*g*frontfrac/2; Fx_b=mu_b*Fz_s; Fz_c=ltr*Fz_s; Fy_c=ay*Fz_c
CASES=[(0,0,-Fz_s),(-Fx_b,0,-Fz_s),(0,Fy_c,-Fz_c),(-Fx_b,Fy_c,-Fz_c)]
