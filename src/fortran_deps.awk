# fortran_deps.awk: Generate the module and include file dependencies
#  of all Fortran source files for the Makefile of Caracal
#
#  Usage (done automatically by make): awk -f fortran_deps.awk [sources]
#
#  For each source file, the object file (same name with ending .o)
#  depends on:
#   - the object files of all modules it uses (if they are defined
#     in one of the given source files; intrinsic or external modules,
#     e.g., iso_c_binding or omp_lib, are ignored)
#   - all files it includes via "include '...'" or '#include "..."',
#     if these exist in the directory of the source file (mpif.h etc.
#     are therefore ignored)
#
#  Part of Caracal, Julien Steffen 2026
#

#
#     Each new source file: determine the object name and the directory
#
FNR == 1 {
   nfile++
   obj[nfile] = FILENAME
   sub(/\.[^.\/]*$/, ".o", obj[nfile])
   dir = FILENAME
   if (sub(/\/[^\/]*$/, "/", dir) == 0) dir = ""
}

{
   line = tolower($0)
}

#
#     Module definitions (but not "module procedure", "module function" etc.)
#
line ~ /^[ \t]*module[ \t]+[a-z0-9_]+[ \t]*(!.*)?$/ {
   name = line
   sub(/^[ \t]*module[ \t]+/, "", name)
   sub(/[^a-z0-9_].*$/, "", name)
   if (name != "procedure") mod_obj[name] = obj[nfile]
   next
}

#
#     Used modules: "use name", "use name, only: ...", "use, intrinsic :: name",
#      "use :: name"
#
line ~ /^[ \t]*use[ \t,:]/ {
   name = line
   sub(/^[ \t]*use[ \t]*/, "", name)
   sub(/^,[ \t]*(non_)?intrinsic[ \t]*/, "", name)
   sub(/^::[ \t]*/, "", name)
   sub(/[^a-z0-9_].*$/, "", name)
   if (name != "") {
      nuse++
      use_file[nuse] = nfile
      use_name[nuse] = name
   }
   next
}

#
#     Included files (Fortran include and preprocessor #include)
#
line ~ /^[ \t]*#?[ \t]*include[ \t]*["']/ {
   name = $0
   sub(/^[^"']*["']/, "", name)
   sub(/["'].*$/, "", name)
   path = dir name
   if (!((nfile, path) in seen)) {
      seen[nfile, path] = 1
      if ((getline tmp < path) >= 0) {
         close(path)
         deps[nfile] = deps[nfile] " " path
      }
   }
}

#
#     Write one dependency line per object file
#
END {
   print "# Generated automatically by fortran_deps.awk, do not edit!"
   for (i = 1; i <= nuse; i++) {
      f = use_file[i]
      name = use_name[i]
      if (!(name in mod_obj)) continue
      if (mod_obj[name] == obj[f]) continue
      if ((f, mod_obj[name]) in seen) continue
      seen[f, mod_obj[name]] = 1
      deps[f] = deps[f] " " mod_obj[name]
   }
   for (i = 1; i <= nfile; i++) {
      if (deps[i] != "") print obj[i] ":" deps[i]
   }
}
