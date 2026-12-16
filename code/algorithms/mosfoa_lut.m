function out = mosfoa_lut(evalFun, lb, ub, Npop, Max_it, seed, variant)
% MOSFOA_LUT  MOSFOA cua nhom tac gia (giu NGUYEN vong lap cua
% code/run_mosfoa6_parallel.m, cac ham loi trong MOSFOA_core/), chi thay ham
% danh gia bang bang tra (bai toan roi rac, tat dinh -> ket qua trung voi
% chay FEM truc tiep). evalFun(Xcont) -> [F (N x 2), key (N x 1 chi so thiet ke)].
% out.REP, out.evalKeys (moi lan danh gia, theo thu tu), out.nUnique.
rng(seed);
% variant 'E' (mac dinh) = E-MOSFOA, 'B' = B-MOSFOA, 'D' = E-MOSFOA + dot bien DE PT (9)-(11) cua [1]; vong lap khop ban chinh thuc
% Thesis/Q3. MOSFOA/2026.11.14 Thong tin chuan Q3/MOSFOA_BD/{E,B}MOSFOA_BD_v3.m (nhanh nVar<=5),
% gom ca sua loi newX(i,:) = Xpos(i,:) o pha kham pha (NCS chon 23/11, B7-42 bai JMST).
if nargin < 7, variant = 'E'; end
Nr = 100; ngrid = 10; GP0 = 0.5; nVar = numel(lb);
keys = zeros(Npop*(Max_it+1), 1); nk = 0;
if variant == 'B'
    Xpos = lb + rand(Npop, nVar) .* (ub - lb);
else
    Xpos = lhsdesign(Npop, nVar) .* (ub - lb) + lb;   % E-MOSFOA: Latin hypercube
end
[Fitness, k0] = evalFun(Xpos); keys(nk+(1:Npop)) = k0; nk = nk + Npop;
DOM = checkDomination(Fitness);
REP.pos = Xpos(~DOM,:); REP.pos_fit = Fitness(~DOM,:);
REP = updateGrid(REP, ngrid);
for T = 1:Max_it
    if variant == 'B'
    theta = pi/2*T/Max_it;
    tEO = (Max_it-T)/Max_it*cos(theta);
    h = selectLeader(REP);
    Xposbest = REP.pos(h,:);
    newX = zeros(Npop, nVar);
    if rand < GP0
        for i = 1:Npop
            jp2 = ceil(nVar*rand);
            im = randperm(Npop);
            rand1 = 2*rand-1; rand2 = 2*rand-1;
            newX(i,:) = Xpos(i,:);
            newX(i,jp2) = tEO*Xpos(i,jp2) + rand1*(Xpos(im(1),jp2)-Xpos(i,jp2)) + rand2*(Xpos(im(2),jp2)-Xpos(i,jp2));
            if newX(i,jp2) > ub(jp2) || newX(i,jp2) < lb(jp2), newX(i,jp2) = Xpos(i,jp2); end
            newX(i,:) = max(min(newX(i,:), ub), lb);
        end
    else
        df = randperm(Npop,5);
        dm = Xposbest - Xpos(df,:);
        for i = 1:Npop
            kp = randperm(5,2);
            newX(i,:) = Xpos(i,:) + rand*dm(kp(1),:) + rand*dm(kp(2),:);
            if i == Npop
                newX(i,:) = exp(-T*Npop/Max_it) .* Xpos(i,:);
            end
            newX(i,:) = max(min(newX(i,:), ub), lb);
        end
    end
    else
    theta = (pi/2) * (T/Max_it)^1.5;
    tEO = (Max_it-T)/Max_it * cos(theta);
    h = selectLeader(REP);
    Xposbest = REP.pos(h,:);
    GPt = GP0 * 0.5 * (1 + cos(pi*T/Max_it));
    newX = zeros(Npop, nVar);
    if rand < GPt
        for i = 1:Npop                                   % nVar = 4 <= 5: buoc "energy-step"
            jp2 = randi(nVar);
            im = randperm(Npop);
            rand1 = 2*rand-1; rand2 = 2*rand-1;
            newX(i,:) = Xpos(i,:);
            newX(i,jp2) = Xpos(i,jp2) + tEO*(Xposbest(jp2) - Xpos(i,jp2)) + ...
                rand1*(Xpos(im(1),jp2)-Xpos(i,jp2)) + rand2*(Xpos(im(2),jp2)-Xpos(i,jp2));
            if variant == 'D'   % E-MOSFOA theo MO TA cua [1], PT (9)-(11): dot bien DE huong leader + lai ghep nhi thuc
                r = im(find(im ~= i, 3));
                Fm = 0.5*(1 - T/Max_it);
                mutant = Xpos(r(1),:) + Fm*(Xpos(r(2),:) - Xpos(r(3),:)) + 0.3*(Xposbest - Xpos(r(1),:));
                cx = rand(1,nVar) < 0.5;
                newX(i,cx) = mutant(cx);
            end
            newX(i,:) = max(min(newX(i,:), ub), lb);
        end
    else
        df = randperm(Npop,5);
        for i = 1:Npop
            kp = randperm(5,2);
            dm_comb = 0.6*(Xposbest - Xpos(df(kp(1)),:)) + 0.4*(Xposbest - Xpos(df(kp(2)),:));
            newX(i,:) = Xpos(i,:) + dm_comb;
            if rand < 0.1
                newX(i,:) = newX(i,:) + 0.01*randn(1,nVar).*(ub - lb);
            end
            if i == Npop
                newX(i,:) = exp(-T*Npop/Max_it) .* Xpos(i,:);
            end
            newX(i,:) = max(min(newX(i,:), ub), lb);
        end
    end
    if T > 0.8*Max_it
        [~, best_idx] = min(sum(REP.pos_fit, 2));
        bestX = REP.pos(best_idx,:);
        for i = 1:round(0.1*Npop)
            newX(i,:) = bestX + 0.01*randn(1,nVar).*(ub - lb);
            newX(i,:) = max(min(newX(i,:), ub), lb);
        end
    end
    end
    [newFit, kT] = evalFun(newX); keys(nk+(1:Npop)) = kT; nk = nk + Npop;
    DOM3 = dominates(newFit, Fitness);
    Xpos(DOM3,:) = newX(DOM3,:);
    Fitness(DOM3,:) = newFit(DOM3,:);
    REP = updateRepository(REP, newX, newFit, ngrid);
    if size(REP.pos,1) > Nr
        REP = deleteFromRepository(REP, size(REP.pos,1) - Nr, ngrid);
    end
end
out.REP = REP; out.evalKeys = keys(1:nk); out.nUnique = numel(unique(out.evalKeys));
end
