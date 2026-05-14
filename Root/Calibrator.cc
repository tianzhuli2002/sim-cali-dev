#include "Calibrator/Calibrator.h"
#include "Calibrator/ZllCalibrationFrame.h"
#include "Calibrator/TtbarSingleLeptonCalibrationFrame.h"


void Calibrator::classFactory(){
    const std::string className = m_config->customOptions().getOption<std::string>("class_name","");
    LOG(INFO) << "Class name: " << className << std::endl;

    if (className == "") {
      LOG(ERROR) << "No class name provided";
      throw std::invalid_argument("");
    }

    if (className == "ZllCalibrationFrame") {
      m_channelFrame = std::make_unique<ZllCalibrationFrame>(this);
     } else if (className == "TtbarSingleLeptonCalibrationFrame" || className == "MyFrame") {
      m_channelFrame = std::make_unique<TtbarSingleLeptonCalibrationFrame>(this);
    // } else if (className == "TtbarSingleLeptonFrame") {
    //   m_channelFrame = std::make_unique<TtbarSingleLeptonFrame>(this);
    // } else if (className == "TtbarTopRecoFrame") {
    //   m_channelFrame = std::make_unique<TtbarTopRecoFrame>(this);
    // } else if (className == "TtbarDileptonFrame") {
    //   m_channelFrame = std::make_unique<TtbarDileptonFrame>(this);
    // } else if (className == "TtbarDileptonFramevyper") {
    //   m_channelFrame = std::make_unique<TtbarDileptonFramevyper>(this);
    } else {
      LOG(ERROR) << "Invalid class name provided";
      throw std::invalid_argument("");
    }
}
