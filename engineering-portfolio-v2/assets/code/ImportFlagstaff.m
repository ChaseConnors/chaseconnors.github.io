% Import your TCX ride and extract an approximate Flagstaff effort.
clear; clc; close all
xml = xmlread('Cycling.tcx');
points = xml.getElementsByTagName('Trackpoint');
n = points.getLength;
data = nan(n,5);
time = NaT(n,1,'TimeZone','UTC');
for k = 1:n
    point = points.item(k-1);
    data(k,:) = [numberTag(point,'DistanceMeters'), ...
        numberTag(point,'AltitudeMeters'),numberTag(point,'LatitudeDegrees'), ...
        numberTag(point,'LongitudeDegrees'),numberTag(point,'Watts')];
    node = point.getElementsByTagName('Time');
    time(k) = datetime(char(node.item(0).getTextContent), ...
        'InputFormat','yyyy-MM-dd''T''HH:mm:ss''Z''','TimeZone','UTC');
end
% Approximate junction coordinates, not official Strava start coordinates.
startLat = 39.99936; startLon = -105.29074;
% This recording passes the junction twice. Search the first half only.
search = 1:floor(n/2);
[~,q] = min((data(search,3)-startLat).^2 + ...
    (cosd(startLat)*(data(search,4)-startLon)).^2);
first = search(q);
[~,q] = min(abs(data(first:end,1)-data(first,1)-4580));
last = first+q-1;
% Change first and last if the exact Strava effort indices become available.
d = data(first:last,1)-data(first,1);
h = data(first:last,2);
p = data(first:last,5);
t = seconds(time(first:last)-time(first));
[dUnique,idx] = unique(d,'stable');
hUnique = h(idx);
% Interpolate at 25 m intervals to reduce sensitivity to GPS sampling.
distance = [ (0:25:dUnique(end))'; dUnique(end) ];
distance = unique(distance);
elevation = interp1(dUnique,hUnique,distance,'linear');
route = table(distance,elevation,'VariableNames',{'Distance_m','Elevation_m'});
writetable(route,'FlagstaffProfile.csv');
effort = table(t,d,h,p,'VariableNames',{'Time_s','Distance_m','Elevation_m','Power_W'});
writetable(effort,'RecordedEffort.csv');
fprintf('Approximate effort: %.1f s, %.1f m, %.1f m net gain\n',t(end),d(end),h(end)-h(1));
valid = isfinite(p(1:end-1)); dt = diff(t); pp = p(1:end-1);
fprintf('Time-weighted mean power (available intervals): %.1f W\n',sum(pp(valid).*dt(valid))/sum(dt(valid)));
figure; plot(distance/1000,elevation,'LineWidth',2); grid on
xlabel('Distance (km)'); ylabel('Elevation (m)'); title('Approximate Flagstaff profile from TCX');
function v = numberTag(node,tag)
    nodes = node.getElementsByTagName(tag);
    if nodes.getLength == 0
        v = NaN;
    else
        v = str2double(char(nodes.item(0).getTextContent));
    end
end
