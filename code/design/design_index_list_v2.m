function IDX = design_index_list_v2(cfg)
% DESIGN_INDEX_LIST_V2  Danh sach chi so toan bo mien thiet ke (nDesign x 4),
% thu tu co dinh: X4 (t_BMC) chay nhanh nhat, roi X3, X2, X1.
[i4, i3, i2, i1] = ndgrid(1:cfg.ub(4), 1:cfg.ub(3), 1:cfg.ub(2), 1:cfg.ub(1));
IDX = [i1(:) i2(:) i3(:) i4(:)];
end
