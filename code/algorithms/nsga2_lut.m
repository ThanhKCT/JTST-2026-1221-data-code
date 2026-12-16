function out = nsga2_lut(evalFun, lb, ub, Npop, Ngen, seed)
% NSGA2_LUT  NSGA-II chuan (Deb et al. 2002): khoi tao ngau nhien, chon
% giai dau nhi phan theo (hang, khoang cach dam dong), lai SBX (eta_c=20,
% pc=0,9), dot bien da thuc (eta_m=20, pm=1/nVar), chon loc (mu+lambda) theo
% sap xep khong troi nhanh + khoang cach dam dong. Ma hoa: chi so catalogue
% lien tuc trong [lb,ub], lam tron khi danh gia - GIONG MOSFOA (cong bang).
% Phuong an khong kha thi nhan cung muc phat [1e12 1e12] nhu MOSFOA.
rng(seed);
nVar = numel(lb); pc = 0.9; pm = 1/nVar; etac = 20; etam = 20;
keys = zeros(Npop*(Ngen+1), 1); nk = 0;
X = lb + rand(Npop, nVar) .* (ub - lb);
[F, k0] = evalFun(X); keys(nk+(1:Npop)) = k0; nk = nk + Npop;
[rk, cd] = local_rank_crowd(F);
for gen = 1:Ngen
    % --- giai dau nhi phan ---
    P = zeros(Npop,1);
    for i = 1:Npop
        a = randi(Npop); b = randi(Npop);
        if rk(a) < rk(b) || (rk(a) == rk(b) && cd(a) > cd(b)), P(i) = a; else, P(i) = b; end
    end
    % --- SBX + dot bien da thuc ---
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
    [FY, kY] = evalFun(Y); keys(nk+(1:Npop)) = kY; nk = nk + Npop;
    % --- chon loc (mu + lambda) ---
    XA = [X; Y]; FA = [F; FY];
    [rA, cA] = local_rank_crowd(FA);
    [~, ord] = sortrows([rA, -cA]);
    sel = ord(1:Npop);
    X = XA(sel,:); F = FA(sel,:); rk = rA(sel); cd = cA(sel);
    % xep hang lai tren quan the moi de khoang cach dam dong nhat quan
    [rk, cd] = local_rank_crowd(F);
end
nd = rk == 1;
out.REP.pos = X(nd,:); out.REP.pos_fit = F(nd,:);
out.evalKeys = keys(1:nk); out.nUnique = numel(unique(out.evalKeys));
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
