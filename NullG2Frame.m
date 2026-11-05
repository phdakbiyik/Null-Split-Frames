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
[G,dGds, D, Eps] = NullG2frame74(r,V, 0);

function [G, dGds, D, Eps] = NullG2frame74(r,V,t_val)
% Computes the Null G2 frame and its derivative 
% for a given null split-octonion curve
%
% INPUTS:
%   r : a unit split octonionic curve r(t) 
%   Example r = [r1(t), r2(t), ..., r7(t)];
%   t_val  : evaluation point for numerical results (e.g., 0)
%   V = [v1(t), v2(t), ..., v7(t)]
% OUTPUTS:
%   G      : 7x7 Null Frenet frame matrix at t_val
%            [xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   dGds   : derivative matrix dGds at t_val
%            d/ds[xi(t), n(t), w1(t),w2(t),w3(t),w4(t),w5(t)]
%   D      :  D matrix at t_val
%   Eps       [eps1,eps2,eps3,eps4,eps5]

%% xi at t_val
syms t 
xi = diff(r,t)
xi0=subs(xi,t,t_val)
%% n at t_val
n = (1/h(xi,V))*(V - (h(V,V)/(2*h(xi,V)))*xi)
n = simplify(n,'Steps',150,...
             'IgnoreAnalyticConstraints',true)
n0=vpa(subs(n,t,t_val),5)
%% w2 at t_val

w2=-transpose(vectorproduct(xi,n))
w2=simplify(w2,'Steps',500,...
             'IgnoreAnalyticConstraints',true)
w20=subs(w2,t,t_val)

%% w1 at t_val

dn=diff(n,t)
co1=h(dn,n)
co2=h(dn,xi)
co3=h(dn,w2)
r1=dn-co1*xi-co2*n+co3*w2
r10=subs(r1,t,t_val)
ro1=sqrt(abs(h(r1,r1)))
w1=r1/ro1
w10=subs(w1,t,t_val)
e10=h(w10,w10)
w1=e10*w1
w10=subs(w1,t,t_val)

%% w4, w5, w3 at t_val

w4=(1/sqrt(2))*(vectorproduct(xi,w1)-vectorproduct(n,w1));
w4=transpose(w4)
w40=subs(w4,t,t_val)
w5=-(1/sqrt(2))*(vectorproduct(xi,w1)+vectorproduct(n,w1));
w5=transpose(w5)
w50=subs(w5,t,t_val)
% w33=(1/sqrt(2))*(vectorproduct(xi,w4)+vectorproduct(n,w4));
w3=vectorproduct(w1,w2)
w3=transpose(w3)
w30=subs(w3,t,t_val)

%%
eps1=e10
eps2=-1
eps3=-e10
eps4=-e10
eps5=e10

Eps=[eps1,eps2,eps3,eps4,eps5]

%% Differential Formulas

dxi=diff(xi,t);
dxi0=subs(dxi,t,t_val);

g0=h(dxi0,n0)
g1=h(dxi0,w10)
g2=h(dxi0,w20)
g3=h(dxi0,w30)
g4=h(dxi0,w40)
g5=h(dxi0,w50)

%% dn


dn0=subs(dn,t,t_val);

ro1=subs(ro1,t,t_val)
ro2=h(dn0,w20)


%% dw1
dw1=diff(w1,t);
dw10=subs(dw1,t,t_val);

d1=h(dw10,w20)
d2=h(dw10,w30)
d3=h(dw10,w40)
d4=h(dw10,w50)


%% %% dw2
dw2=diff(w2,t);
dw20=subs(dw2,t,t_val);

b1=h(dw20,w30)
b2=h(dw20,w40)
b3=h(dw20,w50)



%% dw3
dw3=diff(w3,t);
dw30=subs(dw3,t,t_val);


f1=h(dw30,w40)
f2=h(dw30,w50)


%% dw4
dw4=diff(w4,t);
dw40=subs(dw4,t,t_val);
p=h(dw40,w50)


dw400=vpa(-g4*n0-e10*d3*w10+b2*w20+e10*f1*w30+e10*p*w50,5);
dw40=vpa(dw40,5)
dw400
%% dw5
dw5=diff(w5,t);
dw50=subs(dw5,t,t_val);



%% %% Türev Formülleri
D = [
     g0,      0,   e10*g1,    -g2,      -e10*g3,    -e10*g4    e10*g5;    % xi satırı
     0,     -g0,  e10*ro1,   -ro2,            0,          0,        0;    % n satırı
  -ro1,     -g1,        0,    -d1,      -e10*d2,     -e10*d3,   e10*d4;    % w1 satırı
  -ro2,     -g2,  -e10*d1,      0,      -e10*b1,    -e10*b2,  -e10*b3;    % w2 satırı
     0,     -g3,  -e10*d2,     b1,            0,    -e10*f1,   e10*f2;    % w3 satırı
     0,     -g4,  -e10*d3,     b2,       e10*f1,          0,   e10*p;     % w4 satırı
     0,     -g5,  -e10*d4,     b3,       e10*f2,      e10*p,      0       % w5 satırı
]

D=vpa(D,5)

G=vpa([xi0(1),xi0(2),xi0(3),xi0(4),xi0(5),xi0(6),xi0(7);
    n0(1),n0(2),n0(3),n0(4),n0(5),n0(6),n0(7);
    w10(1),w10(2),w10(3),w10(4),w10(5),w10(6),w10(7);
    w20(1),w20(2),w20(3),w20(4),w20(5),w20(6),w20(7); 
    w30(1),w30(2),w30(3),w30(4),w30(5),w30(6),w30(7);
    w40(1),w40(2),w40(3),w40(4),w40(5),w40(6),w40(7);
    w50(1),w50(2),w50(3),w50(4),w50(5),w50(6),w50(7)],6)
dGds=vpa(D*G,6) 


end


function s=h(a,b)
s=-a(1)*b(1)-a(2)*b(2)-a(3)*b(3)+a(4)*b(4)+a(5)*b(5)+a(6)*b(6)-a(7)*b(7);
end

function s=vectorproduct(a,b)
a1=a(1);
a2=a(2);
a3=a(3);
a4=a(4);
a5=a(5);
a6=a(6);
a7=a(7);
b1=b(1);
b2=b(2);
b3=b(3);
b4=b(4);
b5=b(5);
b6=b(6);
b7=b(7);
A=[0 a6 -a5 -a7 a3 -a2 a4;
   -a6 0 a4 -a3 -a7 a1 a5;
   a5 -a4 0 a2 -a1 -a7 a6;
   -a7 -a3 a2 0 -a6 a5 a1;
   a3 -a7 -a1 a6 0 -a4 a2;
   -a2 a1 -a7 -a5 a4 0 a3;
   -a4 -a5 -a6 a1 a2 a3 0];
B=[b1;
b2;
b3;
b4;
b5;
b6;
b7];
s=vpa(A*B,4)
end

function out = clean_zero(expr, tol)
    if nargin < 2
        tol = 1e-8;
    end
    val = double(vpa(expr));
    if abs(val) < tol
        out = sym(0);
    else
        out = expr;
    end
end
