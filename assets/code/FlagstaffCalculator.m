

clear
clc
close all

% Load route data cumulative road distance (m), elevation (m).
if isfile('FlagstaffProfile.csv')
    route = readtable('FlagstaffProfile.csv');
    distance = route.Distance_m;
    elevation = route.Elevation_m;
    routeName = 'Approximate Flagstaff profile from TCX (unverified endpoints)';
else
    
    distance = (0:500:5000)';
    elevation = [1700 1728 1772 1790 1840 1862 1915 1934 1970 2010 2040]';
    routeName = 'Example route - NOT actual Flagstaff';
end
if numel(distance)<2 || any(~isfinite(distance)) || any(~isfinite(elevation))
    error('Route must contain at least two valid distance/elevation points.')
end
distance = distance-distance(1);
ds = diff(distance);
dh = diff(elevation);
if any(ds<=0) || any(abs(dh)>=ds)
    error('Route distances must increase and elevation changes must be smaller than road distances.')
end
theta = asin(dh./ds);
grade = 100*tan(theta);

% Estimated physical constant
Crr = 0.004;
CdA = 0.32;      % m^2
rho = 0.99;      % kg/m^3, approximate at Boulder elevation
eta = 0.975;     % drivetrain efficiency

fprintf('\nFLAGSTAFF CYCLING CALCULATOR\n%s\n',routeName)
fprintf('Distance: %.2f km | Net elevation gain: %.0f m\n',distance(end)/1000,sum(dh))

choice = -1;
while choice ~= 0
    fprintf('\n1. Predict climbing time\n2. Required power for target time\n')
    fprintf('3. Compare historical Strava efforts\n4. Plot route and power vs. time\n0. Exit\n')
    choice = input('Choose an option: ');
    if ~isnumeric(choice) || ~isscalar(choice) || ~isreal(choice)
        choice = -1;
        fprintf('Enter a single menu number.\n')
        continue
    end

    switch choice
        case 1
            riderMass = positiveInput('Rider mass (kg): ');
            bikeMass = positiveInput('Bike and equipment mass (kg): ');
            power = positiveInput('Average power (W): ');
            [totalTime,velocity,sectionTime] = climbTime(power,riderMass+bikeMass,ds,theta,Crr,CdA,rho,eta);
            fprintf('Predicted time: %s\n',formatTime(totalTime))
            fprintf('Average speed: %.2f km/h\n',sum(ds)/totalTime*3.6)
            fprintf('Power-to-weight: %.2f W/kg\n',power/riderMass)
            fprintf('Net vertical ascent rate: %.0f m/h\n',sum(dh)*3600/totalTime)
            figure
            subplot(2,1,1)
            stairs(distance/1000,[velocity;velocity(end)]*3.6,'LineWidth',2)
            
            xlabel('Distance (km)'); ylabel('Speed (km/h)')
            title('Predicted Speed Along Climb'); grid on
            subplot(2,1,2)
            plot(distance/1000,[0;cumsum(sectionTime)]/60,'LineWidth',2)
            xlabel('Distance (km)'); ylabel('Elapsed time (min)')
            title('Predicted Elapsed Time'); grid on

        case 2
            riderMass = positiveInput('Rider mass (kg): ');
            bikeMass = positiveInput('Bike and equipment mass (kg): ');
            target = positiveInput('Target time (minutes, e.g. 14.5): ')*60;
            objective = @(P) climbTime(P,riderMass+bikeMass,ds,theta,Crr,CdA,rho,eta)-target;
            if objective(1)*objective(2000)>0
                fprintf('Target is outside the model range of 1 to 2000 W.\n')
            else
                power = fzero(objective,[1 2000]);
                fprintf('Required power: %.1f W (%.2f W/kg)\n',power,power/riderMass)
            end

        case 3
            if ~isfile('StravaEfforts.csv')
                fprintf('StravaEfforts.csv not found. See the example CSV and README.\n')
                continue
            end
            efforts = readtable('StravaEfforts.csv');
            actual = efforts.Time_s;
            inputs = [efforts.Power_W efforts.RiderMass_kg efforts.BikeMass_kg actual];
            if isempty(inputs) || any(~isfinite(inputs(:))) || any(inputs(:)<=0)
                fprintf('Effort inputs must be finite positive numbers.\n')
                continue
            end
            predicted = zeros(height(efforts),1);
            for i = 1:height(efforts)
                mass = efforts.RiderMass_kg(i)+efforts.BikeMass_kg(i);
                predicted(i) = climbTime(efforts.Power_W(i),mass,ds,theta,Crr,CdA,rho,eta);
            end
            errorSeconds = predicted-actual;
            percentError = 100*errorSeconds./actual;
            results = table(efforts.Date,efforts.Power_W,actual,predicted,errorSeconds,percentError, ...
                'VariableNames',{'Date','Power_W','Actual_s','Predicted_s','Error_s','Error_pct'});
            disp(results)
            fprintf('Mean absolute percent error: %.2f%%\n',mean(abs(percentError)))
            fprintf('RMSE: %.2f seconds\n',sqrt(mean(errorSeconds.^2)))
            writetable(results,'ValidationResults.csv')
            if ~isfile('FlagstaffProfile.csv')
                fprintf('WARNING: example route; this is not valid Flagstaff validation.\n')
            end
            figure
            scatter(actual/60,predicted/60,60,'filled'); hold on
            limits = [min([actual;predicted])/60 max([actual;predicted])/60];
            if limits(1)==limits(2)
                limits = limits+[-0.5 0.5];
            end
            plot(limits,limits,'k--','LineWidth',1.5)
            axis equal; xlim(limits); ylim(limits); grid on
            xlabel('Actual time (min)'); ylabel('Predicted time (min)')
            title(['Model Validation - ' routeName])
            legend('Efforts','Perfect prediction','Location','best')

        case 4
            riderMass = positiveInput('Rider mass (kg): ');
            bikeMass = positiveInput('Bike and equipment mass (kg): ');
            powerRange = 150:10:500;
            times = zeros(size(powerRange));
            for i = 1:length(powerRange)
                times(i) = climbTime(powerRange(i),riderMass+bikeMass,ds,theta,Crr,CdA,rho,eta);
            end
            figure
            subplot(3,1,1)
            plot(distance/1000,elevation,'LineWidth',2); grid on
            xlabel('Distance (km)'); ylabel('Elevation (m)'); title(routeName)
            subplot(3,1,2)
            stairs(distance/1000,[grade;grade(end)],'LineWidth',2); grid on
            xlabel('Distance (km)'); ylabel('Grade (%)'); title('Road Gradient')
            subplot(3,1,3)
            plot(powerRange,times/60,'LineWidth',2); grid on
            xlabel('Power (W)'); ylabel('Time (min)'); title('Power vs. Climbing Time')
        case 0
            fprintf('Calculator closed.\n')
        otherwise
            fprintf('Invalid option. Try again.\n')
    end
end

% Solve steady-state power balance for every road section.
function [totalTime,velocity,sectionTime] = climbTime(power,mass,ds,theta,Crr,CdA,rho,eta)
    g = 9.81;
    velocity = zeros(length(ds),1);
    sectionTime = zeros(length(ds),1);
    for i = 1:length(ds)
        Fg = mass*g*sin(theta(i));
        Frr = Crr*mass*g*cos(theta(i));
        equation = @(v) (Fg+Frr)*v+0.5*rho*CdA*v^3-eta*power;
        upper = 10;
        while equation(upper)<0
            upper = upper*2;
        end
        velocity(i) = fzero(equation,[0 upper]);
        sectionTime(i) = ds(i)/velocity(i);
    end
    totalTime = sum(sectionTime);
end

% Reject invalid or nonpositive inputs.
function value = positiveInput(prompt)
    value = input(prompt);
    while ~isnumeric(value) || ~isscalar(value) || ~isreal(value) || ~isfinite(value) || value<=0
        fprintf('Enter a finite positive number.\n')
        value = input(prompt);
    end
end

% Round total seconds first to avoid displaying 60 seconds.
function output = formatTime(seconds)
    seconds = round(seconds);
    output = sprintf('%d:%02d',floor(seconds/60),mod(seconds,60));
end
