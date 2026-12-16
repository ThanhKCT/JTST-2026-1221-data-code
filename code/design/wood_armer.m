function [b1, b2, t1, t2] = wood_armer(mx, my, mxy)
% WOOD_ARMER  Mo men thiet ke cot thep ban theo Wood (1968) - Armer (1968).
% Quy uoc: mo men duong gay keo mat "b", am gay keo mat "t".
% Tra ve do lon (>= 0) mo men thiet ke cot thep phuong 1, 2 o mat b va t.
% Tinh theo tung phan tu (vector/ma tran cung kich thuoc).
a = abs(mxy);
% ---- mat b ----
b1 = mx + a; b2 = my + a;
c1 = (mx + a) < 0;                 % mx* < 0 -> mx* = 0, my* = my + mxy^2/|mx|
c2 = (my + a) < 0 & ~c1;           % my* < 0 -> my* = 0, mx* = mx + mxy^2/|my|
b1(c1) = 0; b2(c1) = my(c1) + a(c1).^2 ./ max(abs(mx(c1)), 1e-9);
b2(c2) = 0; b1(c2) = mx(c2) + a(c2).^2 ./ max(abs(my(c2)), 1e-9);
b1 = max(b1, 0); b2 = max(b2, 0);
% ---- mat t ----
t1 = mx - a; t2 = my - a;
c1 = (mx - a) > 0;
c2 = (my - a) > 0 & ~c1;
t1(c1) = 0; t2(c1) = my(c1) - a(c1).^2 ./ max(abs(mx(c1)), 1e-9);
t2(c2) = 0; t1(c2) = mx(c2) - a(c2).^2 ./ max(abs(my(c2)), 1e-9);
t1 = max(-t1, 0); t2 = max(-t2, 0);
end
