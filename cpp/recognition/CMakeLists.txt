koala_add_module(recognition
    ChordalGraphRecognition.cpp
    chordal/MaximumCardinalitySearchChordalGraphRecognition.cpp
    chordal/LexBFSChordalGraphRecognition.cpp
    PerfectGraphRecognition.cpp
    perfect/OddHoles.cpp
    perfect/Jewels.cpp
    perfect/Pyramids.cpp
    perfect/NearCleaners.cpp
)

koala_add_module(cograph
    CographRecognition.cpp
    cograph/CorneilPerlStewartCographRecognition.cpp
    cograph/BretscherCorneilHabibPaulCographRecognition.cpp
    cograph/DahlhausCographRecognition.cpp
    cograph/HabibPaulCographRecognition.cpp
)
