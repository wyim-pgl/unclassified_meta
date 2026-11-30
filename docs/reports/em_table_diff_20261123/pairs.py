import pickle
B = "/data/gpfs/assoc/pgl/develop/unclassified_meta_test/em_opt/classes/"
pairs = {"20": [("3155279", "506594")], "24": [("1097667", "3095358"), ("1917971", "2823234")], "25": [("1855334", "1855338")],
         "28": [("2708338", "2708339")], "33": [("1911079", "2951405")], "35": [("2023338", "442121")],
         "36": [("2006109", "2006110"), ("3122783", "3136115")], "30": [("2741333", "2929076")]}
import glob
for s, ps in pairs.items():
    f = glob.glob(f"{B}RNA_S_{s}_*.pkl")[0]
    cl = pickle.load(open(f, "rb"))["classes"]
    for a, b in ps:
        ca = {k for k, n in cl.items() if n and a in map(str, k)}; cb = {k for k, n in cl.items() if n and b in map(str, k)}
        print(s, a, b, "identical classes" if ca == cb else f"differ: {len(ca)} vs {len(cb)} classes, shared {len(ca & cb)}",
              "reads", sum(cl[k] for k in ca))
