#include "Calibrator/Calibrator.h"
#include "Calibrator/ZllCalibrationFrame.h"
#include "Calibrator/TtbarSingleLeptonCalibrationFrame.h"
#include "Calibrator/TtbarDileptonCalibrationFrame.h"
#include "Calibrator/WcSoftMuonCalibrationFrame.h"

void Calibrator::classFactory(){
    const std::string className = m_config->customOptions().getOption<std::string>("class_name","");
    LOG(INFO) << "Class name: " << className << std::endl;

    if (className == "") {
      LOG(ERROR) << "No class name provided";
      throw std::invalid_argument("");
    }

    if (className == "ZllCalibrationFrame") {
      m_channelFrame = std::make_unique<ZllCalibrationFrame>(this);
    } else if (className == "TtbarSingleLeptonCalibrationFrame") {
      m_channelFrame = std::make_unique<TtbarSingleLeptonCalibrationFrame>(this);
    } else if (className == "TtbarDileptonCalibrationFrame") {
      m_channelFrame = std::make_unique<TtbarDileptonCalibrationFrame>(this);
    } else if (className == "WcSoftMuonCalibrationFrame") {
      m_channelFrame = std::make_unique<WcSoftMuonCalibrationFrame>(
          this, m_config->customOptions().getOption<std::string>("wc_z_veto_file", ""));
    } else {
      LOG(ERROR) << "Invalid class name provided";
      throw std::invalid_argument("");
    }
}
