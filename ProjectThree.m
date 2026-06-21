clear; close; clc;

%% Helicopter Dynamics

function xdot = HeliDynamics(t, initial)


    W = 41000; % lbf
    g = 32.174; % ft/s^2
    m = W/g; % slugs
    Iyy_H = 198000; % slug-ft^2
    L_R = 38.5; % ft
    Ixx_R = 7500; % slug-ft^2
    
    L_0 = W/2;
    L_theta = L_0/(10*(deg2rad(10)));

    omega = 2*pi/2;

    T_0 = 0 * sin(omega*t);
    T_s = 50 * sin(omega*t);

    xdot = zeros(10,1);

    initial(7) = max(initial(7), deg2rad(-5));
    initial(7) = min(initial(7), deg2rad(10));

    initial(9) = max(initial(9), deg2rad(-5));
    initial(9) = min(initial(9), deg2rad(10));

    xdot(1) = initial(2);
    xdot(2) = - ((W*(-sin(initial(5))) - 2*L_0 - 2*L_theta*initial(7)) * sin(initial(5)))/m;
    xdot(3) = initial(4);
    xdot(4) = - ((W*(cos(initial(5))) - 2*L_0 - 2*L_theta*initial(7)) * cos(initial(5)))/m;
    xdot(5) = initial(6);
    xdot(6) = L_theta * initial(9) * L_R / Iyy_H;
    xdot(7) = initial(8);
    xdot(8) = T_0 / Ixx_R;
    xdot(9) = initial(10);
    xdot(10) = T_s / Ixx_R;

end

%% RK4

function [x, vec] = rk4(f, tspan, vec0)

    h = tspan(2) - tspan(1);
    vecOut = zeros(length(vec0), length(tspan));

    vecOut(:, 1) = vec0;
    
    % actually run the integrator lol
    for i = 1:(length(tspan) - 1)

        ti = tspan(i);

        % generate estimated slope rk4 method
        k1 = f(ti, vecOut(:, i));
        k2 = f(ti + 0.5 * h, vecOut(:, i) + 0.5 * h * k1);
        k3 = f(ti + 0.5 * h, vecOut(:, i) + 0.5 * h * k2);
        k4 = f(ti + h, vecOut(:, i) + h * k3);

        % directly predict the next states
        vecOut(:, i+1) = vecOut(:, i) + (h/6) * (k1 + 2*k2 + 2*k3 + k4);
    end

    x = transpose(tspan);
    vec = transpose(vecOut);
end

%% Initial Conditions

initial = zeros(10,1);

dt = 0.001;
tF = 10;
tspan = 0:dt:tF;

[t, x] = rk4(@HeliDynamics, tspan, initial);

[t45, x45] = ode45(@HeliDynamics, tspan, initial);

[t89, x89] = ode89(@HeliDynamics, tspan, initial);

[t23s, x23s] = ode23s(@HeliDynamics, tspan, initial);

%% Standard Plotting

figure('units','pixels','position',[0 0 960 960])
sgtitle("Open Loop Case 2 Helicopter Results RK4")
hold on

subplot(3,1,1);
plot(t, x(:,1), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('X Position (ft)');
title('Helicopter X Position');
grid on

subplot(3,1,2);
plot(t, x(:,3), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Z Position (ft)');
title('Helicopter Z Position');
grid on

subplot(3,1,3);
plot(t, rad2deg(x(:,5)), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{H} ({deg})');
title('Helicopter Pitch Angle');
grid on

figure('units','pixels','position',[0 0 960 960])
sgtitle("Open Loop Case 2 Rotor Results RK4")
hold on

subplot(4,1,1);
plot(t, rad2deg(x(:,7)), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{0} ({deg})');
title('Collective Pitch Angle');
grid on

subplot(4,1,2);
plot(t, rad2deg(x(:,9)), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{s} ({deg})');
title('Cyclic Pitch Angle');
grid on

subplot(4,1,3);
plot(t, rad2deg(x(:,7) + x(:,9)), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{RF} ({deg})');
title('Front Blade Pitch Angle');
grid on

subplot(4,1,4);
plot(t, rad2deg(x(:,7) - x(:,9)), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{RB} ({deg})');
title('Rear Blade Pitch Angle');
grid on

%% Error Plotting

figure('units','pixels','position',[0 0 960 960])
sgtitle("Open Loop Case 2 Helicopter Result Errors")
hold on

subplot(3,1,1);
hold on
plot(t, x(:,1) - x45(:,1), 'LineWidth', 1.5, 'Color', 'r');
plot(t, x(:,1) - x89(:,1), 'LineWidth', 1.5, 'Color', 'g');
plot(t, x(:,1) - x23s(:,1), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('X Position (ft) Error');
title('Helicopter X Position');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

subplot(3,1,2);
hold on
plot(t, x(:,3) - x45(:,3), 'LineWidth', 1.5, 'Color', 'r');
plot(t, x(:,3) - x89(:,3), 'LineWidth', 1.5, 'Color', 'g');
plot(t, x(:,3) - x23s(:,3), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Z Position (ft) Error');
title('Helicopter Z Position');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

subplot(3,1,3);
hold on
plot(t, rad2deg(x(:,5) - x45(:,5)), 'LineWidth', 1.5, 'Color', 'r');
plot(t, rad2deg(x(:,5) - x89(:,5)), 'LineWidth', 1.5, 'Color', 'g');
plot(t, rad2deg(x(:,5) - x23s(:,5)), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Theta_{H} ({deg}) Error');
title('Helicopter Pitch Angle');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

figure('units','pixels','position',[0 0 960 960])
sgtitle("Open Loop Case 2 Rotor Result Errors")
hold on

subplot(4,1,1);
hold on
plot(t, rad2deg(x(:,7) - x45(:,7)), 'LineWidth', 1.5, 'Color', 'r');
plot(t, rad2deg(x(:,7) - x89(:,7)), 'LineWidth', 1.5, 'Color', 'g');
plot(t, rad2deg(x(:,7) - x23s(:,7)), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Theta_{0} ({deg}) Error');
title('Collective Pitch Angle');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

subplot(4,1,2);
hold on
plot(t, rad2deg(x(:,9) - x45(:,9)), 'LineWidth', 1.5, 'Color', 'r');
plot(t, rad2deg(x(:,9) - x89(:,9)), 'LineWidth', 1.5, 'Color', 'g');
plot(t, rad2deg(x(:,9) - x23s(:,9)), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Theta_{s} ({deg}) Error');
title('Cyclic Pitch Angle');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

subplot(4,1,3);
hold on
plot(t, rad2deg(x(:,7) + x(:,9)) - rad2deg(x45(:,7) + x45(:,9)), 'LineWidth', 1.5, 'Color', 'r');
plot(t, rad2deg(x(:,7) + x(:,9)) - rad2deg(x89(:,7) + x89(:,9)), 'LineWidth', 1.5, 'Color', 'g');
plot(t, rad2deg(x(:,7) + x(:,9)) - rad2deg(x23s(:,7) + x23s(:,9)), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Theta_{RF} ({deg}) Error');
title('Front Blade Pitch Angle');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

subplot(4,1,4);
hold on
plot(t, rad2deg(x(:,7) - x(:,9)) - rad2deg(x45(:,7) - x45(:,9)), 'LineWidth', 1.5, 'Color', 'r');
plot(t, rad2deg(x(:,7) - x(:,9)) - rad2deg(x89(:,7) - x89(:,9)), 'LineWidth', 1.5, 'Color', 'g');
plot(t, rad2deg(x(:,7) - x(:,9)) - rad2deg(x23s(:,7) - x23s(:,9)), 'LineWidth', 1.5, 'Color', 'b');
xlabel("Time (s)")
ylabel('Theta_{RB} ({deg}) Error');
title('Rear Blade Pitch Angle');
legend({"ODE 45","ODE 89","ODE 23S"})
grid on

%% Animation

W = 41000; % lbf
g = 32.174; % ft/s^2
m = W/g; % slugs
Iyy_H = 198000; % slug-ft^2
L_R = 38.5; % ft
Ixx_R = 7500; % slug-ft^2

heliL = 60; % ft
heliH = 20; % ft
mastHeight = 15; % ft 

initial = zeros(10,1);

dt = 0.01;
tF = 10;
tspan = 0:dt:tF;

[t, x] = rk4(@HeliDynamics, tspan, initial);

animationOutput = VideoWriter('OpenLoopCase2', 'MPEG-4');
animationOutput.FrameRate = 100;
animationOutput.Quality = 100;
open(animationOutput)
figure('units','pixels','position',[0 0 1920 1080]) 
hold on;
xlabel("X Position (ft)")
ylabel("Z Position (ft)")
axis equal
xlim([-200, 200]);
ylim([-30, 200]);
title("Open Loop Case 2 | Cyclic Input Only")

grid on;

heli = patch(NaN, NaN, 'k');
rotorFront = patch(NaN, NaN, 'b');
rotorBack = patch(NaN, NaN, 'b');
p2 = animatedline('Color', 'g', 'Marker', 'o', 'MarkerSize', 30, 'LineWidth', 3, 'MarkerFaceColor','g');

for i = 1:1:size(tspan, 2)

    if isvalid(p2)
   
        Ax = x(i,1);
        Az = x(i,3);

        R = [cos(x(i, 5)), sin(x(i, 5));
             -sin(x(i, 5)),  cos(x(i, 5))];

        xc = [-heliL/2, heliL/2, heliL/2, -heliL/2];
        zc = [-heliH/2, -heliH/2, heliH/2, heliH/2];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(heli, 'XData', hx, 'YData', hz);

        frontAngle = rad2deg(x(i,7) + x(i,9));
        if frontAngle < 0
            set(rotorFront, 'FaceColor', 'r');
        else
            set(rotorFront, 'FaceColor', 'b');
        end
        set(rotorFront, 'FaceAlpha', min(max(abs(frontAngle)/5 + 0.1, 0.3) , 1));
        xc = [-L_R, 0, 0, -L_R];
        zc = [- 1 + mastHeight, - 1 + mastHeight,+ 1 + mastHeight, + 1 + mastHeight];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(rotorFront, 'XData', hx, 'YData', hz);


        backAngle = rad2deg(x(i,7) - x(i,9));
        if backAngle < 0
            set(rotorBack, 'FaceColor', 'r');
        else
            set(rotorBack, 'FaceColor', 'b');
        end
        set(rotorBack, 'FaceAlpha', min(max(abs(backAngle)/5 + 0.1, 0.3) , 1));
        xc = [L_R, 0, 0, L_R];
        zc = [- 1 + mastHeight, - 1 + mastHeight,+ 1 + mastHeight, + 1 + mastHeight];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(rotorBack, 'XData', hx, 'YData', hz);

        drawnow


        %pause(dt)
        frame = getframe(gcf);
        animationOutput.writeVideo(frame)
    else
        break
    end

end

close(animationOutput)

%% Simulink Closed-Loop Simulation

W = 41000; % lbf
g = 32.174; % ft/s^2
m = W/g; % slugs
Iyy_H = 198000; % slug-ft^2
L_R = 38.5; % ft
Ixx_R = 7500; % slug-ft^2

heliL = 60; % ft
heliH = 20; % ft
mastHeight = 15; % ft 

dt = 0.001;
tF = 60;
tspan = 0:dt:tF;

initial = zeros(10,1);

time_t = linspace(0, tF, size(tspan,2))';
x = linspace(0, 100, size(tspan,2))';
z = linspace(0, 120, size(tspan,2))';

omega = 2*pi/tF;

rx = 30;
rz = 90;
x = rx*cos(omega.*time_t - pi/2);
z = rz*sin(omega.*time_t - pi/2) + rz;

theta = linspace(0, 0, size(tspan,2))';

x_target = [time_t, x];
z_target = [time_t, z];
theta_target = [time_t, theta];

open("HelicopterCLV2.slx");
results = sim("HelicopterCLV2.slx");

x = results.x;
z = results.z;
thetaH = results.thetaH;
theta0 = results.theta0;
thetaS = results.thetaS;
t = results.tout;
tx = results.tx;
tz = results.tz;


%% Simulink Plotting

figure('units','pixels','position',[0 0 960 960])
sgtitle("Closed Loop Case 5 Helicopter Results")
hold on

subplot(3,1,1);
hold on
plot(t, x, 'LineWidth', 1.5);
plot(t, tx);
xlabel("Time (s)")
ylabel('X Position (ft)');
title('Helicopter X Position');
legend({"Actual", "Target"})
grid on

subplot(3,1,2);
hold on
plot(t, z, 'LineWidth', 1.5);
plot(t, tz, 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Z Position (ft)');
title('Helicopter Z Position');
legend({"Actual", "Target"})
grid on

subplot(3,1,3);
plot(t, rad2deg(thetaH), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{H} ({deg})');
title('Helicopter Pitch Angle');
grid on

figure('units','pixels','position',[0 0 960 960])
sgtitle("Closed Loop Case 5 Rotor Results")
hold on

subplot(4,1,1);
plot(t, rad2deg(theta0), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{0} ({deg})');
title('Collective Pitch Angle');
grid on

subplot(4,1,2);
plot(t, rad2deg(thetaS), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{s} ({deg})');
title('Cyclic Pitch Angle');
grid on

subplot(4,1,3);
plot(t, rad2deg(theta0 + thetaS), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{RF} ({deg})');
title('Front Blade Pitch Angle');
grid on

subplot(4,1,4);
plot(t, rad2deg(theta0 - thetaS), 'LineWidth', 1.5);
xlabel("Time (s)")
ylabel('Theta_{RB} ({deg})');
title('Rear Blade Pitch Angle');
grid on

%% Simulink Animation

W = 41000; % lbf
g = 32.174; % ft/s^2
m = W/g; % slugs
Iyy_H = 198000; % slug-ft^2
L_R = 38.5; % ft
Ixx_R = 7500; % slug-ft^2

heliL = 60; % ft
heliH = 20; % ft
mastHeight = 15; % ft 

initial = zeros(10,1);

dt = 0.001;
tF = 60;
tspan = 0:dt:tF;

animationOutput = VideoWriter('ClosedLoopCase5', 'MPEG-4');
animationOutput.FrameRate = 100;
animationOutput.Quality = 100;
open(animationOutput)
figure('units','pixels','position',[0 0 1920 1080]) 
hold on;
xlabel("X Position (ft)")
ylabel("Z Position (ft)")
axis equal
xlim([-200, 200]);
ylim([-30, 200]);
title("Closed Loop Case 5 | Circle Path Following | 6X Speed")

grid on;

heli = patch(NaN, NaN, 'k');
rotorFront = patch(NaN, NaN, 'b');
rotorBack = patch(NaN, NaN, 'b');
p2 = animatedline('Color', 'g', 'Marker', 'o', 'MarkerSize', 30, 'LineWidth', 3, 'MarkerFaceColor','g');

plot(x_target(:,2), z_target(:,2), 'Color', 'g', 'Marker', 'o', 'MarkerSize', 1);
plot(x_target(1,2), z_target(1,2), 'Color', 'g', 'Marker', '*', 'MarkerSize', 30);
plot(x_target(end,2), z_target(end,2), 'Color', 'g', 'Marker', '*', 'MarkerSize', 30);

for i = 1:60:size(t, 1)

    if isvalid(p2)
   
        Ax = x(i);
        Az = z(i);

        R = [cos(thetaH(i)), sin(thetaH(i));
             -sin(thetaH(i)),  cos(thetaH(i))];

        xc = [-heliL/2, heliL/2, heliL/2, -heliL/2];
        zc = [-heliH/2, -heliH/2, heliH/2, heliH/2];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(heli, 'XData', hx, 'YData', hz);

        frontAngle = rad2deg(theta0(i) + thetaS(i));
        if frontAngle < 0
            set(rotorFront, 'FaceColor', 'r');
        else
            set(rotorFront, 'FaceColor', 'b');
        end
        set(rotorFront, 'FaceAlpha', min(max(abs(frontAngle)/5 + 0.1, 0.3) , 1));
        xc = [-L_R, 0, 0, -L_R];
        zc = [- 1 + mastHeight, - 1 + mastHeight,+ 1 + mastHeight, + 1 + mastHeight];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(rotorFront, 'XData', hx, 'YData', hz);


        backAngle = rad2deg(theta0(i) - thetaS(i));
        if backAngle < 0
            set(rotorBack, 'FaceColor', 'r');
        else
            set(rotorBack, 'FaceColor', 'b');
        end
        set(rotorBack, 'FaceAlpha', min(max(abs(backAngle)/5 + 0.1, 0.3) , 1));
        xc = [L_R, 0, 0, L_R];
        zc = [- 1 + mastHeight, - 1 + mastHeight,+ 1 + mastHeight, + 1 + mastHeight];

        rot = R * [xc; zc];

        hx = Ax + rot(1,:);
        hz = Az + rot(2,:);
        set(rotorBack, 'XData', hx, 'YData', hz);

        drawnow


        %pause(dt)
        frame = getframe(gcf);
        animationOutput.writeVideo(frame)
    else
        break
    end

end

close(animationOutput)