import ROOT
import os

# input_file = "/data/leet/FFTutorial/output_histograms_calibration_12_2/Zll_Z_jets_run2.root"

# folders = {
#     "l": "Zll_basic_final_l",
#     "b": "Zll_basic_final_b",
#     "c": "Zll_basic_final_c",
# }
# input_file = "/data/leet/FFTutorial/output_histograms_calibration_12_2/Zll_Z_jets_Powheg_run2.root"

# folders = {
#     "l": "Zll_basic_final_l",
#     "b": "Zll_basic_final_b",
#     "c": "Zll_basic_final_c",
# }



def strip_flavour_suffix(name: str) -> str:
    for suffix in ("_l", "_b", "_c"):
        if name.endswith(suffix):
            return name[:-2]
    return name

def copy_and_rename(src_dir, dst_dir):
    for key in src_dir.GetListOfKeys():
        obj = key.ReadObj()
        key_name = key.GetName()
        out_name = strip_flavour_suffix(key_name)

        if obj.InheritsFrom("TDirectory"):
            new_subdir = dst_dir.mkdir(obj.GetName())
            copy_and_rename(obj, new_subdir)

        elif obj.InheritsFrom("TH1"):
            dst_dir.cd()

            # Rename using the TKey name (the TH1 name is empty in this input file).
            h = obj.Clone(out_name)
            h.SetTitle(obj.GetTitle())
            h.SetDirectory(dst_dir)
            h.Write()

        else:
            dst_dir.cd()
            obj.Clone(out_name).Write()



def main():
    fin = ROOT.TFile.Open(input_file, "READ")
    if not fin or fin.IsZombie():
        raise RuntimeError("Cannot open input file")

    out_dir = os.path.dirname(os.path.abspath(input_file))

    for flavour, folder in folders.items():
        out_name = f"Zll_basic_final_{flavour}.root"
        out_path = os.path.join(out_dir, out_name)
        print(f"[INFO] Writing {out_path}")

        src_dir = fin.Get(f"NOSYS/{folder}")
        if not src_dir:
            print(f"[WARNING] Missing folder: {folder}")
            continue

        fout = ROOT.TFile.Open(out_path, "RECREATE")
        nosys = fout.mkdir("NOSYS")
        dst_dir = nosys.mkdir("Zll_basic_final")

        copy_and_rename(src_dir, dst_dir)

        fout.Close()

    fin.Close()
    print("[DONE]")


if __name__ == "__main__":
    main()
