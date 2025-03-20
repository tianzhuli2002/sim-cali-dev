// Do NOT change. Changes will be lost next time file is generated

#define R__DICTIONARY_FILENAME MyFrame_dict
#define R__NO_DEPRECATION

/*******************************************************************/
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#define G__DICTIONARY
#include "ROOT/RConfig.hxx"
#include "TClass.h"
#include "TDictAttributeMap.h"
#include "TInterpreter.h"
#include "TROOT.h"
#include "TBuffer.h"
#include "TMemberInspector.h"
#include "TInterpreter.h"
#include "TVirtualMutex.h"
#include "TError.h"

#ifndef G__ROOT
#define G__ROOT
#endif

#include "RtypesImp.h"
#include "TIsAProxy.h"
#include "TFileMergeInfo.h"
#include <algorithm>
#include "TCollectionProxyInfo.h"
/*******************************************************************/

#include "TDataMember.h"

// Header files passed as explicit arguments
#include "MyFrame/MyFrame.h"
#include "MyFrame/MyFrame.h"

// Header files passed via #pragma extra_include
#include "MyFrame/MyFrame.h"

// The generated code does not explicitly qualify STL entities
namespace std {} using namespace std;

namespace ROOT {
   static void *new_MyFrame(void *p = nullptr);
   static void *newArray_MyFrame(Long_t size, void *p);
   static void delete_MyFrame(void *p);
   static void deleteArray_MyFrame(void *p);
   static void destruct_MyFrame(void *p);

   // Function generating the singleton type initializer
   static TGenericClassInfo *GenerateInitInstanceLocal(const ::MyFrame*)
   {
      ::MyFrame *ptr = nullptr;
      static ::TVirtualIsAProxy* isa_proxy = new ::TInstrumentedIsAProxy< ::MyFrame >(nullptr);
      static ::ROOT::TGenericClassInfo 
         instance("MyFrame", ::MyFrame::Class_Version(), "MyFrame/MyFrame.h", 20,
                  typeid(::MyFrame), ::ROOT::Internal::DefineBehavior(ptr, ptr),
                  &::MyFrame::Dictionary, isa_proxy, 4,
                  sizeof(::MyFrame) );
      instance.SetNew(&new_MyFrame);
      instance.SetNewArray(&newArray_MyFrame);
      instance.SetDelete(&delete_MyFrame);
      instance.SetDeleteArray(&deleteArray_MyFrame);
      instance.SetDestructor(&destruct_MyFrame);
      return &instance;
   }
   TGenericClassInfo *GenerateInitInstance(const ::MyFrame*)
   {
      return GenerateInitInstanceLocal(static_cast<::MyFrame*>(nullptr));
   }
   // Static variable to force the class initialization
   static ::ROOT::TGenericClassInfo *_R__UNIQUE_DICT_(Init) = GenerateInitInstanceLocal(static_cast<const ::MyFrame*>(nullptr)); R__UseDummy(_R__UNIQUE_DICT_(Init));
} // end of namespace ROOT

//______________________________________________________________________________
atomic_TClass_ptr MyFrame::fgIsA(nullptr);  // static to hold class pointer

//______________________________________________________________________________
const char *MyFrame::Class_Name()
{
   return "MyFrame";
}

//______________________________________________________________________________
const char *MyFrame::ImplFileName()
{
   return ::ROOT::GenerateInitInstanceLocal((const ::MyFrame*)nullptr)->GetImplFileName();
}

//______________________________________________________________________________
int MyFrame::ImplFileLine()
{
   return ::ROOT::GenerateInitInstanceLocal((const ::MyFrame*)nullptr)->GetImplFileLine();
}

//______________________________________________________________________________
TClass *MyFrame::Dictionary()
{
   fgIsA = ::ROOT::GenerateInitInstanceLocal((const ::MyFrame*)nullptr)->GetClass();
   return fgIsA;
}

//______________________________________________________________________________
TClass *MyFrame::Class()
{
   if (!fgIsA.load()) { R__LOCKGUARD(gInterpreterMutex); fgIsA = ::ROOT::GenerateInitInstanceLocal((const ::MyFrame*)nullptr)->GetClass(); }
   return fgIsA;
}

//______________________________________________________________________________
void MyFrame::Streamer(TBuffer &R__b)
{
   // Stream an object of class MyFrame.

   if (R__b.IsReading()) {
      R__b.ReadClassBuffer(MyFrame::Class(),this);
   } else {
      R__b.WriteClassBuffer(MyFrame::Class(),this);
   }
}

namespace ROOT {
   // Wrappers around operator new
   static void *new_MyFrame(void *p) {
      return  p ? new(p) ::MyFrame : new ::MyFrame;
   }
   static void *newArray_MyFrame(Long_t nElements, void *p) {
      return p ? new(p) ::MyFrame[nElements] : new ::MyFrame[nElements];
   }
   // Wrapper around operator delete
   static void delete_MyFrame(void *p) {
      delete (static_cast<::MyFrame*>(p));
   }
   static void deleteArray_MyFrame(void *p) {
      delete [] (static_cast<::MyFrame*>(p));
   }
   static void destruct_MyFrame(void *p) {
      typedef ::MyFrame current_t;
      (static_cast<current_t*>(p))->~current_t();
   }
} // end of namespace ROOT for class ::MyFrame

namespace {
  void TriggerDictionaryInitialization_libMyFrame_Impl() {
    static const char* headers[] = {
"MyFrame/MyFrame.h",
nullptr
    };
    static const char* includePaths[] = {
"/home/sdellasa/QT_SimCalib/fastframes/SimCalibFrame",
"/home/sdellasa/QT_SimCalib/fastframes/install/include",
"/cvmfs/atlas.cern.ch/repo/sw/software/0.5/StatAnalysis/0.5.0/InstallArea/x86_64-el9-gcc13-opt/include",
"/home/sdellasa/QT_SimCalib/fastframes/SimCalibFrame",
"/home/sdellasa/QT_SimCalib/fastframes/install/include",
"/cvmfs/atlas.cern.ch/repo/sw/software/0.5/StatAnalysis/0.5.0/InstallArea/x86_64-el9-gcc13-opt/include",
"/cvmfs/atlas.cern.ch/repo/sw/software/0.5/StatAnalysis/0.5.0/InstallArea/x86_64-el9-gcc13-opt/include/",
"/home/sdellasa/QT_SimCalib/fastframes/SimCalibFrame/build/",
nullptr
    };
    static const char* fwdDeclCode = R"DICTFWDDCLS(
#line 1 "libMyFrame dictionary forward declarations' payload"
#pragma clang diagnostic ignored "-Wkeyword-compat"
#pragma clang diagnostic ignored "-Wignored-attributes"
#pragma clang diagnostic ignored "-Wreturn-type-c-linkage"
extern int __Cling_AutoLoading_Map;
class __attribute__((annotate("$clingAutoload$MyFrame/MyFrame.h")))  MyFrame;
)DICTFWDDCLS";
    static const char* payloadCode = R"DICTPAYLOAD(
#line 1 "libMyFrame dictionary payload"

#ifndef BOOST_BIND_GLOBAL_PLACEHOLDERS
  #define BOOST_BIND_GLOBAL_PLACEHOLDERS 1
#endif
#ifndef BOOST_ALLOW_DEPRECATED_HEADERS
  #define BOOST_ALLOW_DEPRECATED_HEADERS 1
#endif
#ifndef BOOST_BIND_GLOBAL_PLACEHOLDERS
  #define BOOST_BIND_GLOBAL_PLACEHOLDERS 1
#endif
#ifndef BOOST_ALLOW_DEPRECATED_HEADERS
  #define BOOST_ALLOW_DEPRECATED_HEADERS 1
#endif

#define _BACKWARD_BACKWARD_WARNING_H
// Inline headers
#include "MyFrame/MyFrame.h"
#include "MyFrame/MyFrame.h"

#ifdef __CINT__

#pragma extra_include "MyFrame/MyFrame.h";
#pragma link off all globals;
#pragma link off all classes;
#pragma link off all functions;
#pragma link C++ nestedclass;
#pragma link C++ class MyFrame+;

#endif

// Extra includes
#include "MyFrame/MyFrame.h"

#undef  _BACKWARD_BACKWARD_WARNING_H
)DICTPAYLOAD";
    static const char* classesHeaders[] = {
"MyFrame", payloadCode, "@",
nullptr
};
    static bool isInitialized = false;
    if (!isInitialized) {
      TROOT::RegisterModule("libMyFrame",
        headers, includePaths, payloadCode, fwdDeclCode,
        TriggerDictionaryInitialization_libMyFrame_Impl, {}, classesHeaders, /*hasCxxModule*/false);
      isInitialized = true;
    }
  }
  static struct DictInit {
    DictInit() {
      TriggerDictionaryInitialization_libMyFrame_Impl();
    }
  } __TheDictionaryInitializer;
}
void TriggerDictionaryInitialization_libMyFrame() {
  TriggerDictionaryInitialization_libMyFrame_Impl();
}
