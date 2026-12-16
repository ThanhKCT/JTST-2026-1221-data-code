function out = nsga2cd_lut(evalFun, lb, ub, Npop, Ngen, seed)
% NSGA2CD_LUT  NSGA-II (Deb et al. 2002) voi QUAN HE TROI CO RANG BUOC (constrained
% domination, Deb 2000/2002 muc VI), nhu NSGA-II cua PlatEMO dung trong bai JMST:
%   (1) phuong an kha thi troi phuong an khong kha thi;
%   (2) hai phuong an khong kha thi: tong vi pham CV nho hon troi;
%   (3) hai phuong an kha thi: quan he troi thong thuong.
% Moi phan con lai GIONG HET nsga2_lut.m (SBX eta_c=20 pc=0,9; PM eta_m=20 pm=1/nVar;
% giai dau nhi phan; (mu+lambda); ma hoa chi so lien tuc, lam tron khi danh gia).
% evalFun(X) -> [F (N x 2, da phat 1e12 neu khong kha thi), key, CV (N x 1, 0 neu kha thi)].
rng(seed);
nVar = numel(lb); pc = 0.9; pm = 1/nVar; etac = 20; etam = 20;
keys = zeros(Npop*(Ngen+1), 1); nk = 0;
X = lb + rand(Npop, nVar) .* (ub - lb);
[F, k0, CV] = evalFun(X); keys(nk+(1:Npop)) = k0; nk = nk + Npop;
[rk, cd] = local_rank_crowd_cd(F, CV);
for gen = 1:Ngen
    P = zeros(Npop,1);
    for i = 1:Npop
        a = randi(Npop); b = randi(Npop);
        if rk(a) < rk(b) || (rk(a) == rk(b) && cd(a) > cd(b)), P(i) = a; else, P(i) = b; end
    end
    Y = X(P,:);
    for i = 1:2:Npop-1
        if rand < pc
            for j = 1:nVar
                if rand <= 0.5 && abs(Y(i,j)-Y(i+1,j)) > 1e-12
                    [Y(i,j), Y(i+1,j)] = local_sbx(Y(i,j), Y(i+1,j), lb(j), ub(j), etac);
                end
            end
        end
    end
    for i = 1:Npop
        for j = 1:nVar
            if rand < pm, Y(i,j) = local_pm(Y(i,j), lb(j), ub(j), etam); end
        end
    end
    Y = max(min(Y, ub), lb);
    [FY, kY, CVY] = evalFun(Y); keys(nk+(1:Npop)) = kY; nk = nk + Npop;
    XA = [X; Y]; FA = [F; FY]; CA = [CV; CVY];
    [rA, cA] = local_rank_crowd_cd(FA, CA);
    [~, ord] = sortrows([rA, -cA]);
    sel = ord(1:Npop);
    X = XA(sel,:); F = FA(sel,:); CV = CA(sel);
    [rk, cd] = local_rank_crowd_cd(F, CV);
end
nd = rk == 1 & CV == 0;
out.REP.pos = X(nd,:); out.REP.pos_fit = F(nd,:);
out.evalKeys = keys(1:nk); out.nUnique = numel(unique(out.evalKeys));
end

function [rank, crowd] = local_rank_crowd_cd(F, CV)
% Hang: cac mat khong troi cua phuong an kha thi truoc (1, 2, ...); sau do phuong an
% khong kha thi xep theo CV tang dan (CV bang nhau -> cung hang). Khoang cach dam dong
% chi tinh trong cac mat kha thi; khong kha thi = 0.
N = size(F,1); rank = zeros(N,1); crowd = zeros(N,1);
fe = find(CV <= 0); inf_ = find(CV > 0);
if ~isempty(fe)
    [rf, cf] = local_rank_crowd(F(fe,:)); rank(fe) = rf; crowd(fe) = cf; r0 = max(rf);
else
    r0 = 0;
end
if ~isempty(inf_)
    [~, ~, g] = unique(CV(inf_));      % CV bang nhau -> cung hang
    rank(inf_) = r0 + g;
end
end

function [rank, crowd] = local_rank_crowd(F)
N = size(F,1); rank = zeros(N,1); crowd = zeros(N,1);
S = cell(N,1); n = zeros(N,1);
for p = 1:N
    dp = all(F(p,:) <= F,2) & any(F(p,:) < F,2);
    S{p} = find(dp);
    n(p) = sum(all(F <= F(p,:),2) & any(F < F(p,:),2));
end
front = find(n == 0); r = 1;
while ~isempty(front)
    rank(front) = r;
    crowd(front) = local_crowd(F(front,:));
    nxt = [];
    for p = front'
        for q = S{p}'
            n(q) = n(q) - 1; if n(q) == 0, nxt = [nxt; q]; end %#ok<AGROW>
        end
    end
    front = nxt; r = r + 1;
end
end

function c = local_crowd(F)
[N, M] = size(F); c = zeros(N,1);
if N <= 2, c(:) = Inf; return; end
for m = 1:M
    [v, o] = sort(F(:,m)); c(o([1 end])) = Inf;
    rngv = v(end) - v(1); if rngv <= 0, continue; end
    c(o(2:end-1)) = c(o(2:end-1)) + (v(3:end) - v(1:end-2)) / rngv;
end
end

function [c1, c2] = local_sbx(x1, x2, lo, hi, eta)
if x1 > x2, [x1, x2] = deal(x2, x1); end
u = rand; dx = x2 - x1;
beta = 1 + 2*(x1-lo)/dx; alpha = 2 - beta^-(eta+1);
if u <= 1/alpha, bq = (u*alpha)^(1/(eta+1)); else, bq = (1/(2-u*alpha))^(1/(eta+1)); end
c1 = 0.5*((x1+x2) - bq*dx);
beta = 1 + 2*(hi-x2)/dx; alpha = 2 - beta^-(eta+1);
if u <= 1/alpha, bq = (u*alpha)^(1/(eta+1)); else, bq = (1/(2-u*alpha))^(1/(eta+1)); end
c2 = 0.5*((x1+x2) + bq*dx);
c1 = min(max(c1, lo), hi); c2 = min(max(c2, lo), hi);
if rand < 0.5, [c1, c2] = deal(c2, c1); end
end

function y = local_pm(x, lo, hi, eta)
d1 = (x-lo)/(hi-lo); d2 = (hi-x)/(hi-lo); u = rand; mp = 1/(eta+1);
if u < 0.5
    dq = (2*u + (1-2*u)*(1-d1)^(eta+1))^mp - 1;
else
    dq = 1 - (2*(1-u) + 2*(u-0.5)*(1-d2)^(eta+1))^mp;
end
y = min(max(x + dq*(hi-lo), lo), hi);
end
