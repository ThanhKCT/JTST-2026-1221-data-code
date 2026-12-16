function O = design_v2(R, cfg)
% DESIGN_V2  Thiet ke/kiem tra theo TCVN 5574:2018 tu noi luc da rut gon
% (evaluate_fem_v2) -> 2 ham muc tieu va cac rang buoc.
%   f1 = the tich be tong ket cau ben tren DN+DD+DCT+BMC (m3)
%   f2 = khoi luong cot thep thiet ke (tan) = doc + dai + ban (x he so neo/noi)
% Rang buoc (tat ca phai thoa man):
%   g1 xi <= xi_R moi tiet dien dam/ban (alpha_m <= alpha_R)
%   g2 be rong vet nut dai han <= [acrc] (dat duoc voi As <= As(xi_R))
%   g3 dai nen nghieng: Q <= 0,3 Rb b h0 (dam)
%   g4 cat ban khong cot dai: q <= 0,5 Rbt h0 (tren 1 m)
%   g5 choc thung ban duoi ban de can truc: F <= Rbt u h0
%   g6 coc: ben + on dinh N+M <= 1 (TCVN 5575:2012)
%   g7 suc chiu tai coc: gamma_n N <= Rd
%   g8 chuyen vi ngang dinh ben (SLS) <= U_allow (gia thiet thiet ke)
d = R.dims; g = struct(); O = struct('dims', d, 'feasible', false);
if ~R.ok, O.f = [Inf Inf]; O.err = R.err; return; end
rs = cfg.steel.rho/1000;                       % t/m3
Rb = cfg.conc.Rb*1e3; Rbt = cfg.conc.Rbt*1e3; Rsw = cfg.steel.Rsw*1e3;
geomF = cfg.geom.frame;

% ---------------- dam ----------------
names = {'DN','DD','DCT'}; hh = d(1:3);
Vc = 0; Ws = 0; okF = true; okC = true; okQ = true; ratQ = 0; ratM = 0; wmax = 0;
for k = 1:3
    s = names{k}; B = R.beam.(s); b = cfg.b.(s); h = hh(k);
    [~, loc] = ismember(B.name, geomF.name); L = geomF.L(loc);
    a = cfg.det.cover_beam_m + cfg.det.dsw_m + cfg.det.db_beam_m/2;
    Db = rc_flex_design_v2(B.Mpos, B.Mpos_s, b, h, a, cfg.det.db_beam_m, cfg);   % thep duoi
    Dt = rc_flex_design_v2(B.Mneg, B.Mneg_s, b, h, a, cfg.det.db_beam_m, cfg);   % thep tren
    Dl = rc_flex_design_v2(B.M2, 0*B.M2, h, b, a, cfg.det.db_beam_m, cfg);       % uon ngang (moi ben)
    h0 = h - a;
    % cot dai (TCVN 5574:2018 8.1.3.3): Q <= 2 sqrt(1,5 Rbt b h0^2 * 0,75 qsw)
    qsw = B.V.^2 ./ (4.5*Rbt*b*h0^2);
    qsw(B.V <= 0.5*Rbt*b*h0) = 0;
    s_max = min(0.5*h0, cfg.det.sw_max_m);
    qsw_min = max(0.25*Rbt*b, 2*pi/4*cfg.det.dsw_m^2*Rsw/s_max);
    qsw = max(qsw, qsw_min);                    % kN/m
    Asw_s = qsw / Rsw;                          % m2/m (tong dien tich 2 nhanh / buoc)
    % xoan (TCVN 5574:2018 8.1.4, mo hinh ong thanh mong): them 1 nhanh dai
    % T/(2 Ak Rsw) va thep doc T uk/(2 Ak Rs); dai nen T <= 0,1 Rb b^2 h
    bk = b - 2*cfg.det.cover_beam_m - cfg.det.dsw_m; hk = h - 2*cfg.det.cover_beam_m - cfg.det.dsw_m;
    Ak = bk*hk; uk = 2*(bk + hk);
    Asw1_s = Asw_s/2 + B.T/(2*Ak*Rsw);          % m2/m mot nhanh
    Asl_T = B.T*uk/(2*Ak*cfg.steel.Rs*1e3);     % m2
    rT = max(B.T) / (0.1*Rb*min(b,h)^2*max(b,h));
    Vsw = Asw1_s .* uk .* L;                    % m3 (vong kin)
    Aside = (h > 0.7) * 0.001*b*h0;             % thep cau tao mat ben (h > 700 mm)
    Vl = (Db.As + Dt.As + 2*Dl.As + Aside + Asl_T) .* L;
    Ws = Ws + sum(Vl + Vsw) * rs;
    Vc = Vc + b*(h - d(4))*sum(L);   % D17 (28/11): phan suon duoi ban; phan giao ban-dam da tinh trong ban
    okF = okF && all(Db.ok_flex) && all(Dt.ok_flex) && all(Dl.ok_flex);
    okC = okC && all(Db.ok_crack) && all(Dt.ok_crack);
    rq = max(B.V) / (0.3*Rb*b*h0) + rT;         % dai nen: cat + xoan (cong tuyen tinh, an toan)
    okQ = okQ && rq <= 1; ratQ = max(ratQ, rq);
    aR = cfg.steel.xiR*(1-0.5*cfg.steel.xiR);
    ratM = max(ratM, max([B.Mpos; B.Mneg]) / (aR*Rb*b*h0^2));
    wmax = max(wmax, max([Db.acrc_mm; Dt.acrc_mm]));
    O.beam.(s) = struct('As_bot_max', max(Db.As), 'As_top_max', max(Dt.As), 'qsw_max', max(qsw), ...
        'M_pos', max(B.Mpos), 'M_neg', max(B.Mneg), 'V', max(B.V), 'M2', max(B.M2), 'T', max(B.T), ...
        'eta_M', max([B.Mpos; B.Mneg])/(aR*Rb*b*h0^2), 'eta_Q', rq, 'n_crack_governed', sum(Db.As > Db.As_uls*1.001 & Db.As > Db.As_min*1.001) + sum(Dt.As > Dt.As_uls*1.001 & Dt.As > Dt.As_min*1.001), ...
        'steel_t', sum(Vl + Vsw)*rs);
end

% ---------------- ban ----------------
t = d(4); Sl = R.slab;
[~, loc] = ismember(Sl.name, cfg.geom.area.name); Ae = cfg.geom.area.A(loc);
a1 = cfg.det.cover_slab_m + cfg.det.db_slab_m/2; a2 = a1 + cfg.det.db_slab_m;
D1b = rc_flex_design_v2(Sl.m1b, Sl.m1b_s, 1, t, a1, cfg.det.db_slab_m, cfg);
D2b = rc_flex_design_v2(Sl.m2b, Sl.m2b_s, 1, t, a2, cfg.det.db_slab_m, cfg);
D1t = rc_flex_design_v2(Sl.m1t, Sl.m1t_s, 1, t, a1, cfg.det.db_slab_m, cfg);
D2t = rc_flex_design_v2(Sl.m2t, Sl.m2t_s, 1, t, a2, cfg.det.db_slab_m, cfg);
Wslab = sum((D1b.As + D2b.As + D1t.As + D2t.As) .* Ae) * rs;
Ws = Ws + Wslab;
Vc = Vc + t*sum(Ae);
okF = okF && all([D1b.ok_flex; D2b.ok_flex; D1t.ok_flex; D2t.ok_flex]);
okC = okC && all([D1b.ok_crack; D2b.ok_crack; D1t.ok_crack; D2t.ok_crack]);
h0s = t - a2;
% Q <= Qb = 1,5 Rbt b h0^2/c, lay c = 2 h0 (trong khoang h0..3h0, TCVN 5574:2018
% 8.1.3.3.4) -> Qb = 0,75 Rbt b h0; V la trung binh 4 nut cua phan tu tam.
% D6b (28/11): bo cac phan tu nam trong be rong dam (than/canh dam, da kiem tra cat dam)
outB = ~cfg.geom.area.inBeam(loc);
ratV = max(Sl.V(outB)) / (cfg.det.slab_shear_k*Rbt*h0s);
F = 1.35 * 145.2 * cfg.g;                     % kN, ap luc 1 chan de can truc x gamma
u = 2*(1.2 + h0s + 2.4 + h0s);
ratP = F / (Rbt*u*h0s);
if isfield(cfg.det, 'punch_off') && cfg.det.punch_off, ratP = 0; end   % chi dung cho phan tich do nhay D7
aR = cfg.steel.xiR*(1-0.5*cfg.steel.xiR);
ratM = max(ratM, max([Sl.m1b; Sl.m1t]) / (aR*Rb*1*(t-a1)^2));
wmax = max(wmax, max([D1b.acrc_mm; D2b.acrc_mm; D1t.acrc_mm; D2t.acrc_mm]));
O.slab = struct('m_max', max([Sl.m1b; Sl.m2b; Sl.m1t; Sl.m2t]), 'V_max', max(Sl.V(outB)), 'eta_V', ratV, 'eta_punch', ratP, 'steel_t', Wslab, ...
    'As_mean_cm2m', 1e4*mean(D1b.As + D2b.As + D1t.As + D2t.As));

% ---------------- tong hop ----------------
O.f = [Vc, Ws*cfg.det.lap_factor];
P = R.pile;
g.flex = okF; g.crack = okC; g.strut = okQ; g.slab_shear = ratV <= 1; g.punch = ratP <= 1;
g.pile = max(P.ratio_strength, P.ratio_stab) <= 1;
g.geo = cfg.pile.gamma_n * P.N_max <= cfg.pile.Rd_kN;
g.disp = R.top.Uh_max <= cfg.sls.U_allow_m;
% D19 (29/11): coc ong thep D700 ngam than vao DCT (lien ket cung) -> kiem tra coc choc thung DCT
% (TCVN 10304:2014 muc 8.9 ghi chu 3; TCVN 5574:2018 8.1.6). Thap choc thung bi cat boi be rong dam:
% u = min(pi(D+h0p), 2 b_DCT); h0p = h_DCT - l_emb - a_tren. k = 1 chi be tong, k = 2 co cot dai (gioi han tren).
h0p = d(3) - cfg.pile.l_emb_m - (cfg.det.cover_slab_m + cfg.det.db_beam_m/2);
if h0p > 0
    up = min(pi*(cfg.pile.D_m + h0p), 2*cfg.b.DCT);
    ratPP = P.N_max / (cfg.det.pile_punch_k * Rbt * up * h0p);
else
    ratPP = Inf;
end
if isfield(cfg.det,'pile_punch_off') && cfg.det.pile_punch_off, ratPP = 0; end
g.pile_punch = ratPP <= 1;
O.g = g;
O.ratio = struct('M', ratM, 'strut', ratQ, 'slab_shear', ratV, 'punch', ratP, 'pile', max(P.ratio_strength, P.ratio_stab), ...
    'geo', cfg.pile.gamma_n*P.N_max/cfg.pile.Rd_kN, 'disp', R.top.Uh_max/cfg.sls.U_allow_m, 'acrc_mm', wmax, 'pile_punch', ratPP);
O.feasible = all(struct2array(g));
O.cost_VND = Vc*cfg.cost.concrete_VND_m3 + O.f(2)*1000*cfg.cost.steel_VND_kg;
end
