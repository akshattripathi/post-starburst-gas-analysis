import os, subprocess, shutil

os.chdir(os.environ["RDXDIR"])
gal_name = os.environ["RDXDIR"].split("/")[-2]
subprocess.run(["pypeit_obslog", "magellan_fire", "-r", os.environ["RAWDIR"]])
subprocess.run(["pypeit_setup", "-s", "magellan_fire", "-r", os.environ["RAWDIR"], "-c", "all"])

main_path=os.environ["RDXDIR"][:os.environ["RDXDIR"].find("redux")]
magellan_fire_dir = os.environ["RDXDIR"]+"/magellan_fire_A/"
shutil.copy(main_path+"magellan_fire_A.pypeit", magellan_fire_dir)

subprocess.run(["run_pypeit", magellan_fire_dir+"magellan_fire_A.pypeit"])

science_dir = os.environ["RDXDIR"]+"/Science/"
os.chdir(science_dir)
shutil.copy(main_path+"sens_input.sens", science_dir)
s_files = [name for name in os.listdir(science_dir) if name[:11]=="spec1d_fire" and "HD" in name and ".fits" in name]
s_files_nums = []
for s_file in s_files:
    f_ind = s_file.find("HD")
    s_files_nums.append(int(s_file[12:f_ind-1]))
my_s_file = [my_file for my_file in s_files if "spec1d_fire_"+str(min(s_files_nums)) in my_file][0]

subprocess.run(["pypeit_sensfunc", my_s_file, "-s", "sens_input.sens"])
subprocess.run(["pypeit_flux_setup", "./"])

flux_file = science_dir+"magellan_fire.flux"

with open(flux_file, "r") as f:
    lines = f.readlines()

write_again=True
with open(flux_file, "w") as f:
    for line in lines:
        for s_file_num in s_files_nums:
            if "spec1d_fire_" + str(s_file_num) + "-HD" in line:
                f.write("#" + line)
                write_again=False
                break
        if write_again==True:
            f.write(line)
        else:
            write_again=True

subprocess.run(["pypeit_flux_calib", "magellan_fire.flux"])

coadd_file = science_dir+"magellan_fire.coadd1d"

with open(coadd_file, "r") as f:
    lines = f.readlines()

with open(coadd_file, "r") as f:
    for line in lines:
        if "sens_fire_" in line:
            new_line = line[line.find("sens_fire_"):]
            sens_file = new_line[:new_line.find("|")-1]
        if "spec1d_fire_" in line and "HD" not in line:
            first_space = line.split("spec1d_fire")[0]

with open(coadd_file, "w") as f:
    first_time, was_HD=True, False
    A_str = "        A"
    # if the line is coaddfile, we change it; we test if it's sens_func file, if yes, we comment it out
    # if it's not sensitivity func. then we add the function at the end if needed, otherwise, we don't
    # if it's anything else, we write it as is
    for line in lines:
        if "coaddfile" in line:
            f.write("  coaddfile = " + gal_name + "_coadded.fits\n")
        elif "spec1d_fire_" in line:
            for s_file_num in s_files_nums:
                if "spec1d_fire_" + str(s_file_num) + "-HD" in line:
                    f.write("#" + line)
                    was_HD=True
                    break
            if not was_HD:
                fits_file = line.split()[0]
                obs_file = line.split()[2]
                if first_time:
                    f. write(first_space+fits_file+" | "+obs_file+" | "+sens_file+" |"+A_str+"\n")
                    first_time=False
                else:
                    f.write(first_space+fits_file+" | "+obs_file+" | "+str(" "*len(sens_file)) + " | "+A_str[:-1]+"\n")
            else:
                was_HD=False
        else:
            f.write(line)

subprocess.run(["pypeit_coadd_1dspec", "magellan_fire.coadd1d"])
subprocess.run(["pypeit_tellfit", gal_name+"_coadded.fits", "--objmodel", "poly"])
