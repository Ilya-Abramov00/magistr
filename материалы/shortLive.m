close all
clear all

D = 0.5; %c
RT = 1; %c

fd = 1000;
t=3.2;
% sc = ceil(rand()*100+400)
sc = fd*t;
newsig = make_sign (D,RT,sc,fd);

