##############################################
# please add new classes in alphabetical order

AUTOMAKE_OPTIONS = foreign

# List of shared libraries to produce
lib_LTLIBRARIES = \
  libtrack_to_calo.la

#
libtrack_to_calo_la_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib64 \
  -L$(OFFLINE_MAIN)/lib \
  -L$(ROOTSYS)/lib

libtrack_to_calo_la_LIBADD = \
  -lSubsysReco \
  -ltrackbase_historic_io \
  -ltrackbase_historic -ltrack \
  -ltrack_io \
  -lcalo_io \
  -ljetbase \
  -lglobalvertex_io \
  -lcalotrigger \
  -lcalotrigger_io \
  -lffaobjects \
  -lphool \
  -lPhysics \
  -lTree \
  -lRIO \
  -lCore

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include \
  -DHomogeneousField

pkginclude_HEADERS = \
  ChargeCuts.h \
  JetChargeTreeMaker.h \
  TrackToCalo.h \
  TrackVertexMembership.h \
  TriggerSelection.h \
  VertexSelection.h \
  VertexSelectionQA.h \
  VertexSelectionQACandidates.h

libtrack_to_calo_la_SOURCES = \
  JetChargeTreeMaker.cc \
  TrackToCalo.cc \
  TriggerSelection.cc \
  VertexSelection.cc \
  VertexSelectionQA.cc

################################################
# linking tests

noinst_PROGRAMS = \
  testexternals_track_to_calo

BUILT_SOURCES  = testexternals.cc

testexternals_track_to_calo_SOURCES = testexternals.cc
testexternals_track_to_calo_LDADD = libtrack_to_calo.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

##############################################
# please add new classes in alphabetical order

clean-local:
	rm -f $(BUILT_SOURCES)
