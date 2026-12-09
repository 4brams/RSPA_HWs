function [sunspotNum, period] = readData(fileName)
    data = readtable(fileName);
    
    sunspotNum = data.Var4;
    period = datetime(data.Var1, data.Var2, 1);
end