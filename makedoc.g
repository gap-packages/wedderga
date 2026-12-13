#
# This file is a script which compiles the package manual.
#
if fail = LoadPackage("AutoDoc", "2022.07.10") then
    Error("AutoDoc version 2022.07.10 or newer is required.");
fi;

AutoDoc(rec(
    scaffold := rec(
        TitlePage := false,
        includes := [
            "intro.xml",
            "decomp.xml",
            "SSP.xml",
            "idempot.xml",
            "crossed.xml",
            "auxiliar.xml",
            "div-alg.xml",
            "applications.xml",
            "theory.xml",
        ],
        bib := "manualbib.xml",
    ),
    extract_examples := true,
));
