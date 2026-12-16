function T = stats_compare_v2(fname)
% STATS_COMPARE_V2  Bang tong hop + kiem dinh Wilcoxon rank-sum hai phia (hieu chinh
% Holm trong moi ngan sach x chi so) giua moi bien the MOSFOA va NSGA-II/RS.
% Chi so: HV, IGD (tap tra ve) va HV_all, IGD_all (toan bo phuong an da danh gia).
if nargin < 1, fname = 'compare_algorithms_v2.mat'; end
root = fileparts(mfilename('fullpath'));
S = load(fullfile(root, 'results', fname)); C = S.C;
algs = unique({C.alg}, 'stable'); budgets = S.budgets;
mets = {'HV', 'IGD', 'PFfrac', 'HV_all', 'IGD_all', 'PFfrac_all', 'nUnique'};
rows = {};
for b = budgets
    for a = 1:numel(algs)
        sel = [C.budget] == b & strcmp({C.alg}, algs{a});
        r = {b, algs{a}};
        for m = mets, v = [C(sel).(m{1})]; r = [r, {mean(v), std(v)}]; end %#ok<AGROW>
        rows(end+1, :) = r; %#ok<AGROW>
    end
end
vn = {'budget', 'alg'}; for m = mets, vn = [vn, {[m{1} '_mean'], [m{1} '_sd']}]; end %#ok<AGROW>
T = cell2table(rows, 'VariableNames', vn);
writetable(T, fullfile(root, 'results', 'compare_summary_v2.csv'));
% Wilcoxon: moi bien the MOSFOA so voi NSGA-II va RS
mos = algs(contains(algs, 'MOSFOA')); ref = setdiff(algs, mos, 'stable');
W = {};
for b = budgets
    for m = {'HV', 'IGD', 'HV_all', 'IGD_all'}
        pr = {}; p = [];
        for i = 1:numel(mos)
            for j = 1:numel(ref)
                x = [C([C.budget] == b & strcmp({C.alg}, mos{i})).(m{1})];
                y = [C([C.budget] == b & strcmp({C.alg}, ref{j})).(m{1})];
                p(end+1) = ranksum(x, y); %#ok<AGROW>
                better = (median(x) > median(y)) == startsWith(m{1}, 'HV');
                if median(x) == median(y), better = NaN; end
                pr(end+1, :) = {b, m{1}, mos{i}, ref{j}, median(x), median(y), better}; %#ok<AGROW>
            end
        end
        ph = local_holm(p);
        for k = 1:size(pr, 1), W(end+1, :) = [pr(k, :), {p(k), ph(k)}]; end %#ok<AGROW>
    end
end
W = cell2table(W, 'VariableNames', {'budget', 'metric', 'mosfoa', 'vs', 'med_mosfoa', 'med_vs', 'mosfoa_better', 'p', 'p_holm'});
writetable(W, fullfile(root, 'results', 'compare_wilcoxon_v2.csv'));
disp(T(:, {'budget','alg','HV_mean','IGD_mean','PFfrac_mean','HV_all_mean','IGD_all_mean','PFfrac_all_mean','nUnique_mean'}));
disp(W);
end

function ph = local_holm(p)
[ps, o] = sort(p); m = numel(p); adj = zeros(size(p));
run = 0;
for k = 1:m, run = max(run, min(1, (m - k + 1) * ps(k))); adj(k) = run; end
ph = zeros(size(p)); ph(o) = adj;
end
