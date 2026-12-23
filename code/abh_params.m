function P = abh_params(name, varargin)
% ABH_PARAMS  Geometry, flow and numerical parameters of one test case.
%   P = abh_params('straight18')  straight duct, m = 1.8     (January design)
%   P = abh_params('straight2')   straight duct, m = 2       (Bravo & Maury 2023 optimum)
%   P = abh_params('convex28')    straight duct, m = 1/2.8, L = 0.15 m
%   P = abh_params('convex23')    straight duct, m = 1/2.3
%   P = abh_params('throat')      converging ABH with slow-sound throat (new geometry)
%   P = abh_params('hilbert')     straight duct, Hilbert-curve (fractal) cavities
%   Extra name/value pairs overwrite fields, e.g. abh_params('throat','f0',1000)
P.name = name;
P.c0 = 343; P.rho0 = 1.21; P.mu = 1.81e-5; P.gam = 1.4; P.Pr = 0.707;
P.f0 = 1200; P.U0 = 0;               % source frequency, bulk speed in the 94 mm duct
P.dx = 5e-4;                         % grid step (square cells)
P.R = 0.047; P.Dmax = 0.070;         % duct half-height, largest cavity depth
P.N = 20; P.Lam = 0.0075; P.d = 0.0035; P.m = 1.8;
P.ht = P.R;                          % throat half-height (= R : straight duct)
P.Nc = 0;                            % number of cavities in the converging part
P.Lout = 0;                          % diffuser length
P.xa = 0.25;                         % x of the ABH inlet
P.Lx = 0.65; P.Lpml = 0.08; P.xs = 0.10;
P.gridflow = 1;                      % 0 switches convection off
switch name
  case 'straight18', P.m = 1.8;
  case 'straight2',  P.m = 2;
  case 'convex28',   P.m = 1/2.8;
  case 'convex23',   P.m = 1/2.3;
  case 'throat'
    P.d = 0.006; P.ht = 0.005; P.Nc = 7; P.N = 23; P.m = 1;
    P.Dmax = 0.064; P.Lout = 0.12; P.Lx = 0.82; P.f0 = 1320; P.U0 = 5;
  case 'hilbert'                     % straight pipe, fractal cavities on both sides
    P.cav = 'hilbert'; P.a = .008; P.d = .006; P.Lam = .032; P.N = 6; P.m = 1; P.gmin = .3;
    P.f0 = 300; P.xa = .45; P.Lx = 1.35; P.Lpml = .25; P.xs = .28; P.dx = 1e-3;
  case 'empty', P.N = 0;
end
for i = 1:2:numel(varargin), P.(varargin{i}) = varargin{i+1}; end
P.w = 2*pi*P.f0;
P.L = P.N*P.Lam;
end
