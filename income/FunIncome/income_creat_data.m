y1 = readtable('adult.data.csv');
y2 = readtable('adult.test.csv');
y = [y1;y2];
marital = y(:,6);
gender = y(:,10);
y(:,1:14)=[];
outcome = strcmp(y.Var15, {'>50K'});
data1 = readmatrix('adult.data.csv');
data2 = readmatrix('adult.test.csv');
data = [data1;data2];
data(:,[2,4,6,7,8,9,10,14,15])=[];
data(:,5) = data(:,4)-data(:,5);
data(:,4) = [];

divorced = strcmp(marital.Var6, {'Divorced'});
Married_AF_spouse = strcmp(marital.Var6, {'Married-AF-spouse'});
Married_civ_spouse = strcmp(marital.Var6, {'Married-civ-spouse'});
Married_spouse_absent = strcmp(marital.Var6, {'Married-spouse-absent'});
Never_married = strcmp(marital.Var6, {'Never-married'});
Separated = strcmp(marital.Var6, {'Separated'});
Widowed = strcmp(marital.Var6, {'Widowed'});

married = Married_AF_spouse + Married_civ_spouse + Married_spouse_absent + Separated;
never = Never_married;
divorced = divorced + Widowed;

male = strcmp(gender.Var10, {'Male'});

education = data(:,3);

low = education <= 9;
medium = education < 13 - low;
high = education >= 13;

newdata = data(:,[1,5]);

Feature1 = [male, 1-male];
Feature2 = [low, medium, high];
Feature3 = [never, married, divorced];

x = cell(1,6);
y = cell(1,6);
coef = cell(1,6);
information = zeros(6,2);
rng(2679)
count = 1;
for i = 1:2
    for j = 1:3
        index = Feature1(:,i) & Feature2(:,j);
        information(count,:) = [i,j];
        Temp = normalize(newdata(index,:));
        
        randomRows = randperm(size(Temp,1), 3000);
        x{count} = Temp(randomRows,:);
        y{count} = outcome(randomRows,:);
        
        coef{count} = glmfit(x{count}, y{count}, 'binomial', 'link', 'logit');
        count = count + 1;
    end
end

ini_coef = cell2mat(coef);