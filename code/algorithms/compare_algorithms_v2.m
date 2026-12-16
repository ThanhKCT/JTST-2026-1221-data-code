function C = compare_algorithms_v2(L, budgets, nRun, tEval_s, outName)
% COMPARE_ALGORITHMS_V2  Danh gia E-/B-MOSFOA [1] so voi NSGA-II va tim kiem ngau nhien
% tren bang tra toan mien (mat Pareto chinh xac lam chuan) - y 5 phan bien.
%   L       : build_lookup_v2()   budgets : vd [500 1000 2000 4000]
%   nRun    : so lan chay doc lap moi thuat toan (30)
%   tEval_s : thoi gian do duoc cho 1 lan danh gia FEM (s) -> quy ra thoi gian tinh
% Chi so: HV (muc tieu chuan hoa theo [ideal, nadir] cua PF chinh xac, diem
% tham chieu 1,1), IGD (khoang cach Euclid chuan hoa tu PF chinh xac den tap
% tim duoc), ty le diem PF chinh xac tim duoc, so lan danh gia khong trung
% lap, thoi gian quy doi = so lan khong trung lap x tEval_s.
if nargin < 5, outName = 'compare_algorithms_v2.mat'; end
root = fileparts(mfilename('fullpath')); addpath(root); addpath(fullfile(root,'MOSFOA_core'));
cfg = config_v2();
PF = L.PF; ideal = min(PF,[],1); nadir = max(PF,[],1); sc = max(nadir - ideal, eps);
norm = @(F) (F - ideal) ./ sc;
HVtrue = hv2(norm(PF), [1.1 1.1]);
Fpen = L.f; Fpen(~L.feasible,:) = 1e12;
lin = @(I) sub2ind(cfg.ub([4 3 2 1]), I(:,4), I(:,3), I(:,2), I(:,1));  % trung thu tu design_index_list_v2
assert(all(lin(L.idx) == (1:size(L.idx,1))'), 'thu tu bang tra khong khop');
evalFun = @(X) local_eval(X, cfg, Fpen, lin);
algs = {'E-MOSFOA','E-MOSFOA-DE','B-MOSFOA','NSGA-II','RS'};   % [1]: B/E; E-DE = E + PT (9)-(11) cua [1] (ma chinh thuc khong co)
Npop = 20;
C = struct('alg', {}, 'budget', {}, 'run', {}, 'HV', {}, 'IGD', {}, 'PFfrac', {}, 'nUnique', {}, 'time_h', {}, 'front', {}, ...
    'HV_all', {}, 'IGD_all', {}, 'PFfrac_all', {});
k = 0;
for b = budgets
    nIt = b/Npop - 1;
    for a = 1:numel(algs)
        for r = 1:nRun
            seed = 1000*find(budgets==b) + 100*a + r;
            switch algs{a}
                case 'E-MOSFOA', out = mosfoa_lut(evalFun, cfg.lb, cfg.ub, Npop, nIt, seed, 'E');
                case 'E-MOSFOA-DE', out = mosfoa_lut(evalFun, cfg.lb, cfg.ub, Npop, nIt, seed, 'D');
                case 'B-MOSFOA', out = mosfoa_lut(evalFun, cfg.lb, cfg.ub, Npop, nIt, seed, 'B');
                case 'NSGA-II', out = nsga2_lut(evalFun, cfg.lb, cfg.ub, Npop, nIt, seed);
                case 'RS'
                    rng(seed); X = cfg.lb + rand(b, 4).*(cfg.ub - cfg.lb);
                    [Fx, kx] = evalFun(X); out.evalKeys = kx; out.nUnique = numel(unique(kx));
                    out.REP.pos_fit = Fx(~local_dom(Fx),:);
            end
            % tap cuoi cung danh gia: cac nghiem kha thi khong troi trong tap tra ve
            Fs = out.REP.pos_fit; Fs = Fs(all(Fs < 1e11, 2), :); Fs = unique(Fs, 'rows');
            if ~isempty(Fs), Fs = Fs(~local_dom(Fs),:); end
            k = k + 1;
            C(k).alg = algs{a}; C(k).budget = b; C(k).run = r; C(k).front = Fs;
            if isempty(Fs)
                C(k).HV = 0; C(k).IGD = Inf; C(k).PFfrac = 0;
            else
                C(k).HV = hv2(norm(Fs), [1.1 1.1]) / HVtrue;
                D = pdist2(norm(PF), norm(Fs)); C(k).IGD = mean(min(D, [], 2));
                C(k).PFfrac = mean(ismember(PF, Fs, 'rows'));
            end
            C(k).nUnique = out.nUnique; C(k).time_h = out.nUnique * tEval_s / 3600;
            % tap khong troi cua TOAN BO cac phuong an da danh gia (luu tru ngoai):
            % loai bo anh huong cua kich thuoc quan the/kho luu tru den so diem PF
            Fa = Fpen(unique(out.evalKeys),:); Fa = Fa(all(Fa < 1e11,2),:); Fa = unique(Fa,'rows');
            if isempty(Fa)
                C(k).HV_all = 0; C(k).IGD_all = Inf; C(k).PFfrac_all = 0;
            else
                Fa = Fa(~local_dom(Fa),:);
                C(k).HV_all = hv2(norm(Fa), [1.1 1.1]) / HVtrue;
                C(k).IGD_all = mean(min(pdist2(norm(PF), norm(Fa)), [], 2));
                C(k).PFfrac_all = mean(ismember(PF, Fa, 'rows'));
            end
        end
        sel = [C.budget] == b & strcmp({C.alg}, algs{a});
        fprintf('budget %5d %-11s HV %.4f+-%.4f  IGD %.4f+-%.4f  PF%% %.1f | all-eval HV %.4f IGD %.4f PF%% %.1f | unique %.0f  t %.1f h\n', b, algs{a}, ...
            mean([C(sel).HV]), std([C(sel).HV]), mean([C(sel).IGD]), std([C(sel).IGD]), 100*mean([C(sel).PFfrac]), ...
            mean([C(sel).HV_all]), mean([C(sel).IGD_all]), 100*mean([C(sel).PFfrac_all]), mean([C(sel).nUnique]), mean([C(sel).time_h]));
    end
end
save(fullfile(root, 'results', outName), 'C', 'budgets', 'nRun', 'tEval_s', 'HVtrue');
end

function [F, key] = local_eval(X, cfg, Fpen, lin)
I = max(cfg.lb, min(cfg.ub, round(X)));
key = lin(I); F = Fpen(key,:);
end

function d = local_dom(F)
n = size(F,1); d = false(n,1);
for i = 1:n
    d(i) = any(all(F <= F(i,:), 2) & any(F < F(i,:), 2));
end
end

function v = hv2(F, ref)
% sieu the tich 2 muc tieu (cuc tieu), F da chuan hoa
F = F(all(F < ref, 2), :);
if isempty(F), v = 0; return; end
F = sortrows(F); v = 0; prev2 = ref(2);
for i = 1:size(F,1)
    if F(i,2) < prev2
        v = v + (ref(1) - F(i,1)) * (prev2 - F(i,2)); prev2 = F(i,2);
    end
end
end
