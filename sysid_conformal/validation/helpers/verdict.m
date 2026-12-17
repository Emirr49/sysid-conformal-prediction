function verdict(msg, ok)
%VERDICT  Print "[PASS] msg" or "[WARN] msg".
if ok, tag = "PASS"; else, tag = "WARN"; end
fprintf("  [%s] " + msg + "\n", tag);
end
