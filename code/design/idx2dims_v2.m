function dims = idx2dims_v2(idx, cfg)
% IDX2DIMS_V2  Chi so catalogue -> kich thuoc that (m), lam tron de tranh sai so dau phay dong.
idx = max(cfg.lb, min(cfg.ub, round(idx)));
dims = round([cfg.X1_list(idx(1)) cfg.X2_list(idx(2)) cfg.X3_list(idx(3)) cfg.X4_list(idx(4))]*1000)/1000;
end
