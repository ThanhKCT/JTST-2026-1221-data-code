function D = rc_flex_design_v2(M, Ms, b, h, a, ds, cfg)
% RC_FLEX_DESIGN_V2  Thiet ke cot thep doc chiu keo tiet dien chu nhat theo
% TCVN 5574:2018 (dat cot don), roi tang As neu can de thoa man be rong vet
% nut dai han. Vector hoa theo tung tiet dien.
%   M  : mo men tinh toan ULS (kNm, >= 0)       Ms : mo men SLS dai han (kNm, >= 0)
%   b,h,a : be rong, chieu cao, khoang cach tam cot thep den mep keo (m)
%   ds : duong kinh thanh (m)
% Tra ve D.As (m2), D.As_uls, D.As_min, D.xi, D.ok_flex (alpha_m <= alpha_R),
% D.acrc_mm (voi As cuoi), D.ok_crack, D.ok (ca hai).
%
% Cong thuc (TCVN 5574:2018):
%  xi_R = 0,8/(1+eps_s,el/eps_b2)  (8.1.2.2.3);  alpha_R = xi_R(1-0,5 xi_R)
%  alpha_m = M/(Rb b h0^2); As = Rb b h0 (1-sqrt(1-2 alpha_m))/Rs
%  As >= mu_min b h0 (10.3.6)
%  a_crc = phi1 phi2 phi3 psi_s (sigma_s/Es) ls   (8.2.2.2), phi1=1,4 (dai han),
%  phi2=0,5 (thep co gan), phi3=1,0 (uon); psi_s = 1-0,8 Mcrc/M;
%  sigma_s = M/(As z), z = h0 - x/3, x: tiet dien nut dan hoi voi
%  Eb,red = Rb,ser/eps_b1,red (eps_b1,red=0,0015); ls = 0,5 Abt/As ds,
%  10ds <= ls <= 40ds, ls <= 0,4 m; Abt = b*0,5h; Mcrc = 1,3 Rbt,ser b h^2/6.
Rb = cfg.conc.Rb*1e3; Rs = cfg.steel.Rs*1e3; Es = cfg.steel.Es*1e3;   % kPa
xiR = cfg.steel.xiR; aR = xiR*(1-0.5*xiR);
h0 = h - a;
n = max([numel(M), numel(b), numel(h)]);
M = expand(M,n); Ms = expand(Ms,n); b = expand(b,n); h = expand(h,n); h0 = expand(h0,n); ds = expand(ds,n);
am = M ./ (Rb .* b .* h0.^2);
D.ok_flex = am <= aR & h0 > 0;
amc = min(am, aR);
D.As_uls = Rb .* b .* h0 .* (1 - sqrt(1 - 2*amc)) / Rs;
D.As_min = cfg.det.mu_min .* b .* h0;
As0 = max(D.As_uls, D.As_min);
D.As_max = xiR .* h0 .* Rb .* b / Rs;          % As tai xi = xi_R
D.xi = Rs .* As0 ./ (Rb .* b .* h0);
% ---- vet nut: tang As (chia doi) neu can ----
lim = cfg.sls.acrc_lim_long_mm;
acr0 = crack(Ms, As0, b, h, h0, ds, cfg);
need = acr0 > lim;
As = As0;
if any(need)
    lo = As0(need); hi = max(D.As_max(need), lo);
    for it = 1:40
        mid = 0.5*(lo+hi);
        w = crack(Ms(need), mid, b(need), h(need), h0(need), ds(need), cfg);
        okk = w <= lim; hi(okk) = mid(okk); lo(~okk) = mid(~okk);
    end
    As(need) = hi;
end
D.As = As;
D.acrc_mm = crack(Ms, As, b, h, h0, ds, cfg);
D.ok_crack = D.acrc_mm <= lim*1.001;
D.ok = D.ok_flex & D.ok_crack;
end

function w = crack(Ms, As, b, h, h0, ds, cfg)
Es = cfg.steel.Es*1e3; Rbt_ser = cfg.conc.Rbt_ser*1e3;
Ebred = cfg.conc.Rb_ser*1e3/0.0015; al = Es/Ebred;
% truc trung hoa tiet dien nut: b x^2/2 = al As (h0 - x)
x = (-al*As + sqrt((al*As).^2 + 2*b.*al.*As.*h0)) ./ b;
z = h0 - x/3;
sig = Ms ./ (As .* z);                           % kPa
Mcrc = 1.3 * Rbt_ser .* b .* h.^2 / 6;
psi = 1 - 0.8 * Mcrc ./ max(Ms, 1e-9);
psi = min(max(psi, 0.2), 1);
Abt = b .* 0.5 .* h;
ls = 0.5 * Abt ./ As .* ds;
ls = min(max(ls, 10*ds), min(40*ds, 0.4));
w = 1.4 * 0.5 * 1.0 .* psi .* (sig/Es) .* ls * 1e3;   % mm
w(Ms <= Mcrc) = 0;
end

function v = expand(v, n)
if isscalar(v), v = repmat(v, n, 1); else, v = v(:); end
end
