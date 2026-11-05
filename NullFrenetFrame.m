clc;
clear all;
syms t
assume(t,'real')

r = [ ...
    sin(t), ...
    cos(t), ...
    sin(4*t), ...
    sqrt(13)*t, ...
    sin(2*t), ...
    cos(2*t), ...
    cos(4*t)]
V = [ cos(t), ...
     -sin(t), ...
      cos(4*t), ...
      1/sqrt(13), ...
      0, ...
      0, ...
      -sin(4*t)]
[F,dFds, D, Eps] = NullFrenetframe74(r,V, 0);

function [F, dFds, D, Eps] = NullFrenetframe74(r,V,t_val)
% Computes the Null Frenet frame and its derivative 
% for a given null split-octonion curve
%
% INPUTS:
%   r : a split octonionic curve r(t) 
%   Example r = [r1(t), r2(t), ..., r7(t)];
%   t_val  : evaluation point for numerical results (e.g., 0)
%   V = [v1(t), v2(t), ..., v7(t)]
% OUTPUTS:
%   F      : 7x7 Null Frenet frame matrix at t_val
%            [xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   dFds   : derivative matrix dFds at t_val
%            d/ds[xi(t), n(t), eps1*w1(t),eps2*w2(t),eps3*w3(t),eps4*w4(t),eps5*w5(t)]
%   D      :  D matrix at t_val
%   Eps       [eps1,eps2,eps3,eps4,eps5]

%% xi t_val
syms t 

xi = diff(r,t)
xi0=subs(xi,t,t_val)
%% n
n = (1/h(xi,V))*(V - (h(V,V)/(2*h(xi,V)))*xi)
n = simplify(n,'Steps',150,...
             'IgnoreAnalyticConstraints',true)
n0=vpa(subs(n,t,t_val),5)


%% w1
dxi=diff(xi,t)
ro=h(dxi,n);
ro0=subs(ro,t,t_val)
R1=dxi-ro*xi;

R1 = simplify(R1,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

ro11=sqrt(abs(h(R1,R1)))

ro11 = simplify(ro11,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

eps1=sign(h(R1,R1))

eps1 = simplify(eps1,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

eps1=subs(eps1,t,t_val) 
ro1=eps1*ro11
ro10=vpa(subs(ro1,t,t_val),5)
w1=R1/ro1;
w10=vpa(subs(w1,t,t_val),5)

%% w2
dn=diff(n,t)
ro2=eps1*h(dn,w1);

ro2 = simplify(ro2,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
ro20=vpa(subs(ro2,t,t_val),5)


R2=dn+ro*n-ro2*w1;

R2 = simplify(R2,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

ro33=sqrt(abs(h(R2,R2)))

ro33 = simplify(ro33,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

eps2=sign(h(R2,R2))

eps2 = simplify(eps2,'Steps',150,...
               'IgnoreAnalyticConstraints',true);

eps2=subs(eps2,t,t_val)
ro3=eps2*ro33
ro30=vpa(subs(ro3,t,t_val),5)
w2=R2/ro3
w20=vpa(subs(w2,t,t_val),5)



%% w3
dw1=diff(w1,t)
ro4=eps1*eps2*h(dw1,w2)
ro4 = simplify(ro4,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
ro40=vpa(subs(ro4,t,t_val),5)

R3=eps1*dw1+ro1*n+ro2*xi-ro4*w2;
R3 = simplify(R3,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
ro55=sqrt(abs(h(R3,R3)))
ro55 = simplify(ro55,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
eps3=sign(h(R3,R3))
eps3 = simplify(eps3,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
eps3=subs(eps3,t,t_val)
ro5=eps3*ro55
ro50=vpa(subs(ro5,t,t_val),5)
w3=R3/ro5
w30=vpa(subs(w3,t,t_val),5)


%% w4
dw2=diff(w2,t)
ro6=eps2*eps3*h(dw2,w3)
ro6 = simplify(ro6,'Steps',150,...
               'IgnoreAnalyticConstraints',true);
ro60=vpa(subs(ro6,t,t_val),5)
R4=eps2*dw2+ro3*xi-ro4*w1-ro6*w3; %%%ro4 artıydı!!!
ro77=sqrt(abs(h(R4,R4)));
eps4=sign(h(R4,R4))
eps4=subs(eps4,t,t_val)
ro7=eps4*ro77
ro70=vpa(subs(ro7,t,t_val),5)
w4=R4/ro7
w40=vpa(subs(w4,t,t_val),5)


%% w5
dw3=diff(w3,t)
ro8=eps3*eps4*h(dw3,w4)
ro80=subs(ro8,t,t_val)
R5=eps3*dw3+ro5*w1+ro6*w2-ro8*w4;
ro99=sqrt(abs(h(R5,R5)))
eps5=sign(h(R5,R5))
eps5=subs(eps5,t,t_val)
ro9=eps5*ro99
ro90=vpa(subs(ro9,t,t_val),5)
w5=R5/ro99
w50=vpa(subs(w5,t,t_val),5)

%% ro_10 
dw4=diff(w4,t)
rox=eps5*eps4*h(dw4,w5)
rox0=vpa(subs(rox,t,t_val),5)


%%

Eps=[eps1,eps2,eps3,eps4,eps5]

%% Türev Formülleri
D = [
     ro0,      0, ro10,      0,      0,       0,      0;   % xi satırı
     0,     -ro0, ro20,   ro30,      0,       0,      0;   % n satırı
 -ro20,  -ro10,     0,  ro40,   ro50,       0,      0;   % w1 satırı
 -ro30,      0, -ro40,      0,   ro60,   ro70,      0;  % w2 satırı
     0,      0, -ro50,  -ro60,      0,   ro80,   ro90;  % w3 satırı
     0,      0,      0, -ro70,  -ro80,      0,   rox0;  % w4 satırı
     0,      0,      0,     0,  -ro90, -rox0,      0   % w5 satırı
]
D=vpa(D,5)

F=vpa([xi0(1),xi0(2),xi0(3),xi0(4),xi0(5),xi0(6),xi0(7);
    n0(1),n0(2),n0(3),n0(4),n0(5),n0(6),n0(7);
    w10(1),w10(2),w10(3),w10(4),w10(5),w10(6),w10(7);
    w20(1),w20(2),w20(3),w20(4),w20(5),w20(6),w20(7); 
    w30(1),w30(2),w30(3),w30(4),w30(5),w30(6),w30(7);
    w40(1),w40(2),w40(3),w40(4),w40(5),w40(6),w40(7);
    w50(1),w50(2),w50(3),w50(4),w50(5),w50(6),w50(7)],6)
dFds=vpa(D*F,6) 
end

function s=h(a,b)
s=-a(1)*b(1)-a(2)*b(2)-a(3)*b(3)+a(4)*b(4)+a(5)*b(5)+a(6)*b(6)-a(7)*b(7);
end