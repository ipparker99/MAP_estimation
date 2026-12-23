
kf = 24;
Df = 15.1E-06;
hf = 2;
lnkf = log(kf);
lnCf = log(kf / Df * 1E-06); % units log(J/cm^3/K)
lnhf = log(hf);

ks = 60.7;
Ds = 14.9E-06;
lnks = log(ks);
lnCs = log(ks / Ds * 1E-06);
lnhs = log(1500);

lnaf = log(1E+06);
lnas = log(1E+06);
logitRf = -inf;
logitRs = -inf;
lnRth = -inf;
sx = 122;
sy = 100;
P = 1;
Nx = 2^9;
f = [15, 15] * 1E-06;

% Experiment (f and Xprobe)
experiment = load("ni_data_stats.mat","Xprobe");
Xprobe = experiment.Xprobe; % units of um

% % Reference data
% ref = load(phasefile,"X","Y","phase");
% X = ref.X * 1e6; % convert m to um
% Y = ref.Y * 1e6; % convert m to um
% ref.interpolant = scatteredInterpolant(X, Y, ref.phase);
% ref.phase_interp = ref.interpolant(Xprobe(:,1),Xprobe(:,2));

% Forward model call
x_max = calculate_x_max(lnks, lnCs, f, Xprobe);

T0tilde = ForwardModel("iso", "iso", false, true).solve( ...
        {lnkf}, {}, lnCf, lnaf, logitRf, lnhf, ...
        {lnks},  {},  lnCs, lnas, logitRs, lnhs, ...
        lnRth, sx, sy, 0, P, f, x_max, Nx, Xprobe ...
    );

phase = angle(T0tilde); % obtain phase of temperature
phase = rad2deg(phase); % convert phase from rad to deg

% Plot raw phase
figure(1);
clf;
hold on
scatter3(Xprobe(:,1), Xprobe(:,2), phase(:,1,1,1), 30, phase(:,1,1,1),'filled')

% Method for choosing x_max
function x_max = calculate_x_max(lnks, lnCs, f, Xprobe)
    Ds = exp(get_val(lnks)-get_val(lnCs)); % mm^2/s
    Lths = sqrt(reshape(Ds,1,1,[]) ./ pi ./ reshape(f,1,1,1,1,[])); % um
    x_max = max(5*max(sqrt(sum(Xprobe.^2, 2))), 30*Lths);
end