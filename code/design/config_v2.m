function cfg = config_v2()
% CONFIG_V2  Cau hinh bai toan Bai 6 - PHIEN BAN SUA THEO PHAN BIEN VONG 2
% (Ke_hoach_sua_bai_JTST_vong2.md). Khac code/ (v1):
%   - f1 = the tich be tong (m3), f2 = khoi luong cot thep THIET KE (kg)
%     theo TCVN 5574:2018 tu noi luc cua tung phuong an (Q1).
%   - Mien thiet ke mo rong, buoc 0,10 m (dam) / 0,05 m (ban) (Q2).
%   - Trich noi luc theo GROUP va theo TUNG to hop (388 ULSB + 20 SLSDH),
%     khong dung to hop bao (y 6 phan bien; OTO la tai di dong).
% Don vi noi bo cua mo hinh SAP la Tonf-m; moi dai luong luu ra .mat da
% quy ve kN, m (x g = 9.80665).

root = fileparts(mfilename('fullpath'));
cfg.root = root;
cfg.name = 'Ben so 1 Chan May - Bai 6 v2 (sua theo phan bien vong 2)';
cfg.g = 9.80665;                       % Tonf -> kN

% --- Mo hinh ---
cfg.sdb_path          = fullfile(root, 'model', 'Ben so 1 Chan May.sdb');           % ban lam viec v2
cfg.sdb_baseline_path = fullfile(fileparts(root), 'Mo hinh SAP', 'Ben so 1 Chan May.sdb'); % PRISTINE, khong ghi de
cfg.results_dir = fullfile(root, 'results');

% --- Ten tiet dien/vat lieu trong SAP (khong doi) ---
cfg.sec.DN  = 'DN';   cfg.b.DN  = 1.00;  cfg.mat.DN  = 'M400-DN';
cfg.sec.DD  = 'DD';   cfg.b.DD  = 1.00;  cfg.mat.DD  = 'M400-DN';
cfg.sec.DCT = 'DCT';  cfg.b.DCT = 1.30;  cfg.mat.DCT = 'M400-DCT';
cfg.sec.BMC = 'BMC';                     cfg.mat.BMC = 'M400';
cfg.sec.PILE = 'Coc1';
cfg.sec.MR  = 'MR';   % 18 phan tu 1,55x1,40 m - giu co dinh

% --- Group tao trong prepare_model_v2.m ---
cfg.grp.DN = 'G_DN'; cfg.grp.DD = 'G_DD'; cfg.grp.DCT = 'G_DCT';
cfg.grp.BMC = 'G_BMC'; cfg.grp.PILE = 'G_COC'; cfg.grp.TOP = 'G_DINH';
cfg.deck_top_Z = 0.0;

% --- Bien thiet ke (Q2) ---
cfg.X1_list = 0.50:0.10:2.00;   % h_DN  (m)  16 gia tri (mo rong xuong tu 0,80 - D18, 28/11)
cfg.X2_list = 0.80:0.10:2.00;   % h_DD  (m)  13
cfg.X3_list = 0.60:0.10:2.50;   % h_DCT (m)  20 (mo rong xuong tu 1,00 - D18, 28/11)
cfg.X4_list = 0.20:0.05:0.45;   % t_BMC (m)   6
cfg.lists = {cfg.X1_list, cfg.X2_list, cfg.X3_list, cfg.X4_list};
cfg.lb = [1 1 1 1];
cfg.ub = cellfun(@numel, cfg.lists);
cfg.nDesign = prod(cfg.ub);     % 24.960 (16.224 cu + 8.736 mo rong)
cfg.isOldGrid = @(dims) dims(:,1) >= 0.795 & dims(:,3) >= 0.995;   % thuoc mien cu (results/enum), con lai o results/enum_ext
cfg.baseline_dims = [1.55 1.55 1.95 0.35];   % thiet ke goc (khong nam tren luoi buoc 0,10)

% --- To hop tai trong (408 to hop co ban) ---
cfg.combos_ULS = arrayfun(@(i) sprintf('ULSB-%03d', i), 1:388, 'UniformOutput', false);
cfg.combos_SLS = arrayfun(@(i) sprintf('SLSDH-%02d', i), 1:20, 'UniformOutput', false);
cfg.combo_batch = 97;           % so to hop chon cung luc khi trich shell (gioi han bo nho)

% --- Vat lieu theo TCVN 5574:2018 (y 2) ---
% M400 (R=40 MPa mau lap phuong 150) -> cap do ben B30 (Bang 6.7/6.8, 6.11)
cfg.conc.class   = 'B30';
cfg.conc.Rb      = 17.0;    % MPa  cuong do chiu nen tinh toan
cfg.conc.Rbt     = 1.15;    % MPa
cfg.conc.Rb_ser  = 22.0;    % MPa
cfg.conc.Rbt_ser = 1.75;    % MPa
cfg.conc.Eb      = 32500;   % MPa
cfg.conc.eps_b2  = 0.0035;  % bien dang cuc han nen (tai trong ngan han)
cfg.conc.rho     = 2.5;     % t/m3 (BTCT) - chi dung cho chi phi/kiem tra; f1 tinh theo the tich
cfg.steel.grade  = 'CB300-V';
cfg.steel.Rs     = 260;     % MPa  (TCVN 5574:2018 Bang 6.14, CB300-V: Rs=260)
cfg.steel.Rsc    = 260;     % MPa
cfg.steel.Rsw    = 210;     % MPa  cot dai CB300-V (Rsw = 0,8 Rs, lam tron 210)
cfg.steel.Rs_ser = 300;     % MPa
cfg.steel.Es     = 200000;  % MPa
cfg.steel.rho    = 7850;    % kg/m3
cfg.steel.eps_s_el = cfg.steel.Rs / cfg.steel.Es;
cfg.steel.xiR    = 0.8 / (1 + cfg.steel.eps_s_el / cfg.conc.eps_b2);  % TCVN 5574:2018 (8.1.2.2.3)

% --- Cau tao (thuyet minh TKBVTC-SC2023: lop BV 75 mm vung nuoc len xuong / 50 mm tren mat nuoc) ---
cfg.det.cover_beam_m = 0.075;     % dam: mat duoi gan vung nuoc len xuong
cfg.det.cover_slab_m = 0.060;     % ban: TCVN 9346:2012 Bang 1, khi quyen tren mat nuoc bien, BT 30 MPa -> 60 mm (D5b, 28/11)
cfg.det.db_beam_m    = 0.028;     % duong kinh thanh doc dam (tinh a, acrc)
cfg.det.db_slab_m    = 0.016;     % duong kinh thanh ban
cfg.det.dsw_m        = 0.012;     % duong kinh cot dai
cfg.det.mu_min       = 0.001;     % ham luong toi thieu (TCVN 5574:2018 10.3.6: 0,1 %)
cfg.det.sw_max_m     = 0.30;      % buoc dai lon nhat
cfg.det.Asw_min_ratio = 0.0;      % (tinh theo qsw >= 0,25 Rbt b)
cfg.det.slab_shear_k = 0.75;      % Qb = k Rbt b h0 cho ban khong cot dai (c = 2h0)
cfg.det.lap_factor   = 1.10;      % he so neo, noi chong, thep cau tao them (ap cho khoi luong thep)

% --- Gioi han trang thai su dung ---
cfg.sls.acrc_lim_long_mm  = 0.10;  % TCVN 9346:2012 Bang 1: khi quyen tren mat nuoc, ngoai troi <= 0,1 mm (D5, 28/11)
cfg.sls.acrc_lim_short_mm = 0.20;  % [acrc,2]
cfg.sls.defl_ratio        = 1/400; % f/L cho dam, ban (TCVN 5574:2018 Bang M.1 tham khao) - kiem tra hau
cfg.sls.U_allow_m         = min(16.0/300, 0.100); % TCVN 11820-5:2021 Bang 12: dinh ben tren nen coc <= H/300, <= 100 mm; H = +3,50 - (-12,50) = 16 m (D10, 28/11)

% --- Coc ong thep D700 (TCVN 5575:2012) ---
cfg.pile.D_m = 0.70;  cfg.pile.t_m = 0.0126;
cfg.pile.f_MPa = 3150*0.0980665/1.05;   % Fy=3150 kG/cm2 -> 308,9 MPa; f = Fy/gamma_M
cfg.pile.E_MPa = 206000;
cfg.pile.gamma_c = 1.0;
cfg.pile.Rd_kN = 450*9.80665;           % theo ho so thiet ke (xac nhan 14-12-2026)
cfg.pile.gamma_n = 1.15;
cfg.pile.l_emb_m = 0.70;               % D19: ngam than coc vao DCT 1,0 D (lien ket cung, TCVN 10304:2014 8.9) - do nhay: 0,10 m (lien ket khop)
cfg.det.pile_punch_k = 1.0;            % D19: coc choc thung DCT, chi be tong (do nhay: 2,0 = co cot dai)

% --- Don gia hau kiem (chi phi) - TAM, cho nguoi dung cung cap gia dia phuong ---
cfg.cost.concrete_VND_m3 = 2.2e6;
cfg.cost.steel_VND_kg    = 2.3e4;

% --- Hang so hinh hoc (do bang prepare_model_v2.m) ---
gf = fullfile(root, 'model', 'geom_v2.mat');
if isfile(gf)
    G = load(gf); cfg.geom = G.geom;
    [cfg.geom.area.inBeam, cfg.geom.area.dFace] = slab_in_beam_mask(cfg.geom, cfg);   % D6b
else
    cfg.geom = struct();
end
end
