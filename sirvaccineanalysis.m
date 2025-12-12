beta = 0.025;  % rate of infection
nu = 0.05;     % rate of vaccination
gamma = 0.005; % rate of recovery

% S-I plane
figure(1)
[S, I, R] = meshgrid(-1:0.05:1, -1:0.05:1, 0);
dS = -beta.*S.*I-nu.*S;
dI = beta.*S.*I-gamma.*I;
magnitude = sqrt(dS.^2+dI.^2);
dS = dS./magnitude;
dI = dI./magnitude;
quiver(S, I, dS, dI, 0.5, 'b')
axis([-1 1 -1 1])
xlabel('S (unitless)')
ylabel('I (unitless)')
title('S-I phase plane')

% I-R plane
figure(2)
[S, I, R] = meshgrid(0, -1:0.05:1, -1:0.05:1);
dI = beta.*S.*I-gamma.*I;
dR = gamma.*I+nu.*S;
magnitude = sqrt(dI.^2+dR.^2);
dI = dI./magnitude;
dR = dR./magnitude;
quiver(I, R, dI, dR, 0.5, 'b')
axis([-1 1 -1 1])
xlabel('I (unitless)')
ylabel('R (unitless)')
title('I-R phase plane')

% S-R plane
figure(3)
[S, I, R] = meshgrid(-1:0.05:1, 0, -1:0.05:1);
dS = -beta.*S.*I-nu.*S;
dR = gamma.*I+nu.*S;
magnitude = sqrt(dS.^2+dR.^2);
dS = dS./magnitude;
dR = dR./magnitude;
quiver(S, R, dS, dR, 0.5, 'b')
axis([-1 1 -1 1])
xlabel('S (unitless)')
ylabel('R (unitless)')
title('S-R phase plane')

% Equilibrium points, linearization, and eigenspace analysis
syms S I R Beta Gamma Nu
eq1 = -Beta*S*I-Nu*S == 0;
eq2 = Beta*S*I-Gamma*I == 0;
eq3 = Gamma*I+Nu*S == 0;
sol = solve([eq1, eq2, eq3], [S, I]);
sol.S
sol.I
subs(sol.S, {Beta Gamma Nu}, {beta gamma nu})
subs(sol.I, {Beta Gamma Nu}, {beta gamma nu})
J = jacobian([-Beta*S*I-Nu*S, Beta*S*I-Gamma*I, Gamma*I+Nu*S], [S, I, R])
J = subs(J, {S I R}, {0,0,0})
[evecs, evals] = eig(J)
diag(subs(evals, {Beta Gamma Nu}, {beta gamma nu}))