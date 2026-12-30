% Numerical checks of the LAMP_M3E model outside the interface (GNU Octave).
% Run with run_tests.sh, or see README.md.
global nFail; nFail = 0;
function check(name,val,lo,hi)
  global nFail; ok = all(val(:) >= lo & val(:) <= hi);
  if ~ok, nFail = nFail + 1; end
  st = {'FAIL','ok  '}; printf('%s  %-62s %s  [%g, %g]\n',st{ok+1},name,mat2str(val,4),lo,hi);
end
function r = hyst(S)
  global Hloop_Apm mu0
  H = Hloop_Apm(:); [M,p,hi] = modelHysteresis(S,H); Mf = M - p.ParaDia;
  r.Hc = estimateHc(H,Mf)*mu0*1e3; r.ratio = hi.Hcr_mT/r.Hc; r.sq = estimateAtH0(H,Mf)/max(abs(Mf));
end
only = @(k) double((1:9)' == k);
row = @(k,sz,sp,sd,psd,md) [k sz sp sd psd md 0 0 0 1];

% Hysteresis limits
r = hyst(mk(row(1,80,0,100,0,0),only(1)));     check('SD magnetite Mrs/Ms (theory 0.5)',r.sq,0.48,0.51); check('SD magnetite Hcr/Hc (theory >= 1.09)',r.ratio,1.09,1.35);
r = hyst(mk(row(1,5000,0,0,0,100),only(1)));   check('MD magnetite Mrs/Ms',r.sq,0.007,0.05); check('MD magnetite Hcr/Hc (Day limit 4)',r.ratio,4,6);
r = hyst(mk(row(1,80,0,30,0,70),only(1)));     check('30 % SD + 70 % MD plots in the PSD field: Mrs/Ms',r.sq,0.1,0.5); check('30 % SD + 70 % MD plots in the PSD field: Hcr/Hc',r.ratio,1.5,4);

% Absolute saturation magnetization and backfield parameters
A = absoluteMixtureProperties(mk(row(1,80,0,100,0,0),only(1))); check('Magnetite Ms (Am2/kg)',A.Ms_Am2kg,92,93.5);
[~,~,~,m] = modelIRM(mk([],only(1)),[1 10 100 300 1000 2700]',-[0 10 30 50 100 300 1000]'); check('S-ratio of default magnetite row',m.Sratio,0.95,1); check('HIRM/SIRM of default magnetite row',m.HIRM,0,0.03);
[~,~,~,m] = modelIRM(mk([],only(5)),[1 10 100 300 1000 2700]',-[0 10 30 50 100 300 1000]'); check('S-ratio of goethite is negative',m.Sratio,-1,-0.9);

% Ms must not change with the anisotropy controls
S = mk(); A1 = absoluteMixtureProperties(S); S.orientationFactor = 1.5; A2 = absoluteMixtureProperties(S);
check('Ms ratio with and without orientation factor',A2.Ms_Am2kg/A1.Ms_Am2kg,1-1e-9,1+1e-9);
check('Loop Mrs / SIRM (must not exceed 1)',A2.MrsLoop_Am2kg/A2.SIRM_Am2kg,0.5,1);

% Frequency dependence
fd = @(S) 100*(1 - [0 1]*modelFrequencyChi(S,[465;4650])/([1 0]*modelFrequencyChi(S,[465;4650])));
check('chi_fd (%) without SP grains',fd(mk(row(1,80,0,100,0,0),only(1))),0,1e-6);
check('chi_fd (%) of 20 nm SP magnetite',fd(mk(row(1,20,100,0,0,0),only(1))),5,16);

% Thermal demagnetization
T = [20 100 150 300 560 600 700]'; Mr = modelThermalDemag(mk(row(1,80,0,100,0,0),only(1)),T);
check('Thermal curve starts at 1',Mr(1),1-1e-9,1+1e-9); check('Thermal curve never increases',max(diff(Mr)),-1,1e-9); check('SD magnetite remanence at 600 C',Mr(6),0,0.02);
Mr = modelThermalDemag(mk([],only(5)),T); check('Goethite remanence at 150 C (Neel 120 C)',Mr(3),0,0.02);
a = blockingTemperatureKT(35,13,1e-9,100,580,0.43,2,20); b = blockingTemperatureKT(35,13,1e-9,1e5*3.156e7,580,0.43,2,20); check('Longer time lowers the blocking temperature (C)',a-b,1,400);
check('Hematite 27.5 nm blocks near 20 C',blockingTemperatureKT(27.5,9.4,1e-9,100,675,0.5,4,20),5,35);
check('Goethite 58.7 nm blocks near 20 C',blockingTemperatureKT(58.7,0.97,1e-9,100,120,0.5,4,20),5,35);

% ARM
[~,~,~,m] = modelARM(mk(row(1,80,0,100,0,0),only(1)),(0:5:200)'); check('SD chiARM/SIRM (1e-3 m/A)',1e3*m.chiARM_over_SIRM_mA,1,2.1);

% Titanomagnetite: x and Curie temperature of natural samples (Jackson & Bowles 2018)
x = [0.31 0.35 0.37 0.58]; Tc = [382 355 341 179]; e = zeros(1,4);
for k = 1:4, Q = applyTitanoComposition(P,x(k)); e(k) = Q(2).Tc - Tc(k); end
check('Titanomagnetite Tc minus published values (C)',e,-15,15);
Q = applyTitanoComposition(P,0.60); check('TM60 Ms (kA/m; published 125-141)',Q(2).Ms_kAm,120,150);

% M(T) and the Verwey transition
S = mk(row(1,80,0,100,0,0),only(1)); S.mtField_mT = 400; Tl = linspace(-180,20,320)'; Th = (20:25:700)';
[Tm,M] = modelMT(S,Th,Tl); at = @(T) interp1(Tm,M,T);
check('M(T) starts at the lowest VFTB temperature (C)',min(Tm),-180,-180);
check('Magnetite M(T): drop at the Verwey transition, 0.4 T (%; measured 6.7-7.5)',100*(1 - at(-179)/at(-120)),6,8);
check('Magnetite M(T): midpoint of the Verwey step (C; -153)',interp1(M(Tm < -130),Tm(Tm < -130),(at(-179)+at(-131))/2),-156,-150);
S.mtField_mT = 100; [Tm2,M2] = modelMT(S,Th,Tl); check('Magnetite Ms at -135 C against 20 C (measured 1.055)',at(-135)/at(20),1.045,1.065);
check('The Verwey drop is larger in a weaker field (0.1 T, %)',100*(1 - interp1(Tm2,M2,-179)/interp1(Tm2,M2,-120)),20,33.4);
S = mk(row(4,500,0,0,0,0),only(4)); S.domFrac(4,:) = [0 0 0 0 1 0 0]; S.mtField_mT = 400; [Tm3,M3] = modelMT(S,Th,Tl); check('Hematite M(T): M is lower below the Morin transition',interp1(Tm3,M3,-40)/interp1(Tm3,M3,15),0.8,0.97);

% Window layout and bar labels
d = {[15 5 470 890],[35 555 700 230],[165 505 210 24],[35 280 700 210]}; k = {'tabs','axes','control','axes'};
Q = scaledLayout(d,k,[0 1 1 1],[1660 900]); check('Layout: design positions at 1660 x 900 (px)',max(max(abs(Q-vertcat(d{:})))),0,1e-9);
g = inf; for w = [1300 700; 1536 760; 1907 1000; 2560 1380]', Q = scaledLayout(d,k,[0 1 1 1],w'); g = min([g, Q(2,2)-Q(3,2)-Q(3,4), Q(3,2)-Q(4,2)-Q(4,4)]); end
check('Layout: smallest gap between menu and plots, 4 window sizes (px)',g,5,60);
[y,~,lim] = barLabelLayout([0.08 0.9 0 -0.02]); check('Bar labels: space above the highest label (% of range)',100*(lim(2)-max(y))/0.92,8,20);

printf('\n%d check(s) failed\n',nFail); if nFail > 0, exit(1); end
