clear
close all
clc

v1 = [11 3 1 7 0 0 4 9 9];
v2 = [9 7 6 5 0 0 2 1 0];
exp = 6;

mod(v1 + exp.*v2,15)
