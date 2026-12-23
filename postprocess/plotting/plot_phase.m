function [] = plot_phase(resultsfile, constfile, statsfile, phasefile)
% Map estimate
map = load(resultsfile, "x");
lnkf = map.x(1);
lnCf = map.x(2);
lnhf = map.x(3);
lnks = map.x(4);
lnCs = map.x(5);

% Constants
consts = load(constfile);
lnhs = consts.lnhs;
lnaf = consts.lnaf;
lnas = consts.lnas;
logitRf = consts.logitRf;
logitRs = consts.logitRs;
lnRth = consts.lnRth;
sx = consts.sx;
sy = consts.sy;
P = consts.P;
Nx = consts.Nx;


% Experiment (f and Xprobe)
experiment = load(statsfile,"f","Xprobe");
f = experiment.f;
Xprobe = experiment.Xprobe; % units of um

% Reference data
ref = load(phasefile,"X","Y","phase");
X = ref.X * 1e6; % convert m to um
Y = ref.Y * 1e6; % convert m to um
ref.interpolant = scatteredInterpolant(X, Y, ref.phase);
ref.phase_interp = ref.interpolant(Xprobe(:,1),Xprobe(:,2));

% Forward model call
x_max = calculate_x_max(lnks, lnCs, f, Xprobe);

T0tilde = ForwardModel("iso", "iso", false, true).solve( ...
        {lnkf}, {}, lnCf, lnaf, logitRf, lnhf, ...
        {lnks},  {},  lnCs, lnas, logitRs, lnhs, ...
        lnRth, sx, sy, 0, P, f, x_max, Nx, Xprobe ...
    );

phase = angle(T0tilde); % obtain phase of temperature
phase = rad2deg(phase); % convert phase from rad to deg

%% Figures
% Plot residual vs. predicted value
figure(1); 
clf
diff = ref.phase_interp - phase(:,1,1,1);
plot(phase(:,1,1,1,1),diff, '.')
hold on
yline(0)
xlabel("Predicted Phase (deg)")
ylabel("Residual phase: observed minus predicted (deg)")

% Plot difference between reference and predicted on grid
figure(2);
clf
scatter3(Xprobe(:,1),Xprobe(:,2), diff, 30, diff,'filled')
xlabel("X (um)")
ylabel("Y (um)")
zlabel("Residual phase: observed minus predicted (deg)")
colorbar
fontsize(18,"points")

% Plot predicted vs. observed phase
figure(3); 
clf; 
hold on
plot(ref.phase_interp, phase(:,1,1,1),'.')
plot([min(phase,[],"all"),0],[min(phase,[],"all"),0])
xlabel("Observed phase (deg)")
ylabel("Predicted phase (deg)")
fontsize(18,"points")

% Plot raw phase
figure(4);
clf;
hold on
scatter3(Xprobe(:,1), Xprobe(:,2), phase(:,1,1,1), 30, phase(:,1,1,1),'filled')
end


% Method for choosing x_max
function x_max = calculate_x_max(lnks, lnCs, f, Xprobe)
    Ds = exp(get_val(lnks)-get_val(lnCs)); % mm^2/s
    Lths = sqrt(reshape(Ds,1,1,[]) ./ pi ./ reshape(f,1,1,1,1,[])); % um
    x_max = max(5*max(sqrt(sum(Xprobe.^2, 2))), 10*Lths);
end