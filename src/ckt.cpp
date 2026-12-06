#include "MinMax.hh"
#include "NetworkClass.hh"
#include "Transition.hh"
#include "sizer.h"
#include "ckt.h"
#include <tcl.h>
#include <tclDecls.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <ostream>
#include <sstream>
#include <set>
#include <string>
#include <unordered_map>
#include "sta/ConcreteNetwork.hh"
#include "sta/PortExtCap.hh"
#include "sta/InputDrive.hh"
// #include "dbSta/dbNetwork.hh"
#include "db_sta/dbNetwork.hh"
#include "sta/PatternMatch.hh"
#include "sta/PortDelay.hh"
#include "sta/Sdc.hh"

#include "ord/OpenRoad.hh"
#include "odb/db.h"
#include "ord/Timing.h"
#include "est/EstimateParasitics.h"
#include "lef_layer_rc.h"
// #include "dpl/Opendp.h"
#include "grt/GlobalRouter.h"
#include "db_sta/dbSta.hh"
#include "utils.h"
#define NUM_VTS 3
#define NUM_SIZES 10
#define SDC_FILE_POSTFIX ".sizer"
#define SDC_CONVERT_TCL "./SDC/convert_sdc.tcl"
#include "sta/Sta.hh"
#include "ConcreteParasitics.hh"
#include "ConcreteParasiticsPvt.hh"
#include <filesystem>
// using namespace std;
using namespace sta;

void skip(istream& is);

namespace {

bool isInputLike(odb::dbIoType io_type)
{
    return io_type == odb::dbIoType::INPUT || io_type == odb::dbIoType::INOUT;
}

bool isOutputLike(odb::dbIoType io_type)
{
    return io_type == odb::dbIoType::OUTPUT || io_type == odb::dbIoType::INOUT;
}

bool isPadDataPin(odb::dbITerm* iterm)
{
    if(iterm == nullptr || iterm->getInst() == nullptr ||
       iterm->getInst()->getMaster() == nullptr || iterm->getMTerm() == nullptr) {
        return false;
    }
    return iterm->getInst()->getMaster()->isPad() &&
           iterm->getMTerm()->getName() == "PAD";
}

bool isExternalPadOnlyNet(odb::dbNet* db_net)
{
    if(db_net == nullptr || db_net->getBTerms().empty() ||
       db_net->getITerms().empty()) {
        return false;
    }

    for(auto* iterm : db_net->getITerms()) {
        if(iterm == nullptr || iterm->getMTerm() == nullptr ||
           iterm->getMTerm()->getMaster() == nullptr) {
            return false;
        }
        const odb::dbMasterType type
            = iterm->getMTerm()->getMaster()->getType();
        if(!(type.isPad() || type.isCover()) ||
           iterm->getMTerm()->getName() != "PAD") {
            return false;
        }
    }

    return true;
}

int markExternalPadOnlyNetsDontTouch(odb::dbBlock* block)
{
    if(block == nullptr) {
        return 0;
    }

    int marked = 0;
    for(auto* db_net : block->getNets()) {
        if(isExternalPadOnlyNet(db_net) && !db_net->isDoNotTouch()) {
            db_net->setDoNotTouch(true);
            ++marked;
        }
    }
    return marked;
}

bool isBoundaryBuffer(odb::dbInst* inst)
{
    if(inst == nullptr || inst->getMaster() == nullptr) {
        return false;
    }
    const string inst_name = inst->getName();
    if(inst_name.rfind("buffer_coord", 0) == 0) {
        return true;
    }
    const string master_name = inst->getMaster()->getName();
    return inst->getMaster()->isCore() &&
           (master_name.find("BUF") != string::npos ||
            master_name.find("INV") != string::npos);
}

[[noreturn]] void abortIllegalExternalPadBoundaryChain(
    const string& direction,
    odb::dbBTerm* bterm,
    odb::dbNet* upstream_net,
    odb::dbInst* buffer,
    odb::dbNet* downstream_net,
    odb::dbITerm* pad)
{
    const string bterm_name = bterm == nullptr ? "" : bterm->getName();
    const string upstream_name =
        upstream_net == nullptr ? "" : upstream_net->getName();
    const string downstream_name =
        downstream_net == nullptr ? "" : downstream_net->getName();
    const string buffer_name = buffer == nullptr ? "" : buffer->getName();
    const string master_name =
        buffer == nullptr || buffer->getMaster() == nullptr
            ? ""
            : buffer->getMaster()->getName();
    const string pad_inst_name =
        pad == nullptr || pad->getInst() == nullptr ? "" : pad->getInst()->getName();
    const string pad_pin_name =
        pad == nullptr || pad->getMTerm() == nullptr ? "" : pad->getMTerm()->getName();
    std::cerr << "illegal IO boundary buffering: direction=" << direction
              << " bterm=" << bterm_name
              << " upstream net=" << upstream_name
              << " buffer inst=" << buffer_name
              << " buffer master=" << master_name
              << " downstream net=" << downstream_name
              << " pad inst=" << pad_inst_name
              << " pad pin=" << pad_pin_name << std::endl;
    assert(false && "illegal external PAD boundary buffer chain");
    std::abort();
}

void scanIllegalExternalPadBoundaryChain(odb::dbBlock* block)
{
    if(block == nullptr) {
        return;
    }
    // Only top-level ports can start or end the forbidden chain.  Walking
    // their connected nets avoids scanning every instance in large DEFs.
    for(auto* bterm : block->getBTerms()) {
        if(bterm == nullptr || bterm->getSigType().isSupply() ||
           bterm->getNet() == nullptr ||
           bterm->getNet()->getSigType().isSupply()) {
            continue;
        }
        auto* port_net = bterm->getNet();

        if(isInputLike(bterm->getIoType())) {
            for(auto* buffer_input : port_net->getITerms()) {
                auto* buffer = buffer_input == nullptr
                                   ? nullptr
                                   : buffer_input->getInst();
                if(buffer == nullptr || buffer_input->getSigType().isSupply() ||
                   !isBoundaryBuffer(buffer) ||
                   !isInputLike(buffer_input->getIoType())) {
                    continue;
                }
                for(auto* buffer_output : buffer->getITerms()) {
                    auto* pad_net = buffer_output->getNet();
                    if(buffer_output->getSigType().isSupply() ||
                       !isOutputLike(buffer_output->getIoType()) ||
                       pad_net == nullptr || pad_net->getSigType().isSupply() ||
                       pad_net == port_net) {
                        continue;
                    }
                    for(auto* pad : pad_net->getITerms()) {
                        if(isPadDataPin(pad) && isInputLike(pad->getIoType())) {
                            abortIllegalExternalPadBoundaryChain(
                                "port_to_pad", bterm, port_net, buffer,
                                pad_net, pad);
                        }
                    }
                }
            }
        }

        if(isOutputLike(bterm->getIoType())) {
            for(auto* buffer_output : port_net->getITerms()) {
                auto* buffer = buffer_output == nullptr
                                   ? nullptr
                                   : buffer_output->getInst();
                if(buffer == nullptr || buffer_output->getSigType().isSupply() ||
                   !isBoundaryBuffer(buffer) ||
                   !isOutputLike(buffer_output->getIoType())) {
                    continue;
                }
                for(auto* buffer_input : buffer->getITerms()) {
                    auto* pad_net = buffer_input->getNet();
                    if(buffer_input->getSigType().isSupply() ||
                       !isInputLike(buffer_input->getIoType()) ||
                       pad_net == nullptr || pad_net->getSigType().isSupply() ||
                       pad_net == port_net) {
                        continue;
                    }
                    for(auto* pad : pad_net->getITerms()) {
                        if(isPadDataPin(pad) && isOutputLike(pad->getIoType())) {
                            abortIllegalExternalPadBoundaryChain(
                                "pad_to_port", bterm, pad_net, buffer,
                                port_net, pad);
                        }
                    }
                }
            }
        }
    }
}

}  // namespace

// Sort the list by leakage
//

bool compLeak(LibCellInfo* a, LibCellInfo* b) {
    return (a->leakagePower < b->leakagePower);
}

string Circuit::getFullPinName(PIN& pin) {
    string full_pin_name;
    if(pin.owner != UINT_MAX) {
        full_pin_name = g_cells[pin.owner].name + "/" + pin.name;
    }
    else {
        full_pin_name = pin.name;
    }
    return full_pin_name;
}

bool Circuit::isDontUse(string master) {
    for(int j = 0; j < _sizer->dontUseCell.size(); j++) {
        if(_sizer->dontUseCell[j] == master) {
            return true;
        }
    }
    return false;
}

void Circuit::assertNoIllegalExternalPadBoundaryChain()
{
    scanIllegalExternalPadBoundaryChain(
        _ord_design == nullptr ? nullptr : _ord_design->getBlock());
}

void Circuit::InitData() {
    /// SDC
    //
    for(unsigned i = 0; i < _sizer->numModes; ++i) {
        string _clk_name;
        string _clk_port;
        double _clk_period;
        double _guardband;
        double _power_clk_period;

        map< unsigned, double > _inrtran, _inftran;
        map< unsigned, unsigned > _driverInPins;
        map< unsigned, unsigned > _driverOutPins;
        map< unsigned, double > _infdelays;
        map< unsigned, double > _inrdelays;
        map< string, double > _outdelays;

        _sizer->clk_name.push_back(_clk_name);
        _sizer->clk_port.push_back(_clk_port);
        _sizer->clk_period.push_back(_clk_period);
        _sizer->guardband.push_back(_guardband);
        _sizer->power_clk_period.push_back(_power_clk_period);

        _sizer->inrtran.push_back(_inrtran);
        _sizer->inftran.push_back(_inftran);
#ifdef DRIVER_CELL
        map< unsigned, string > _drivers;
        _sizer->drivers.push_back(_drivers);
        _sizer->driverInPins.push_back(_driverInPins);
        _sizer->driverOutPins.push_back(_driverOutPins);
#endif
        _sizer->infdelays.push_back(_infdelays);
        _sizer->inrdelays.push_back(_inrdelays);
        _sizer->outdelays.push_back(_outdelays);
    }

    // LIB
    //
    //
    for(unsigned i = 0; i < _sizer->numCorners; ++i) {
        vector< NET > _net;
        vector< LibCellTable* > _main_lib_cell_tables;            // MMMC
        unordered_map< string, LibCellInfo > _libs;               // MMMC
        map< string, int > _node2id;                              // MMMC
        map< string, list< LibCellInfo* > > _func_lib_cell_list;  // MMMC
        double _maxTran = 0.0;

        _sizer->main_lib_cell_tables.push_back(_main_lib_cell_tables);
        _sizer->libs.push_back(_libs);
        _sizer->node2id.push_back(_node2id);
        _sizer->maxTran.push_back(_maxTran);
        g_nets.push_back(_net);
        _sizer->func_lib_cell_list.push_back(_func_lib_cell_list);
        _sizer->cap_lib_cell_vec.resize(1);
    }
}

void Circuit::Parser(string benchmark) {
    InitData();
    cout << "Load design... " << _sizer->benchname << endl;
    // _sta = new sta::Sta;
    init_opensta();
    ifstream infile;
    _ord_timing->makeEquivCells();
    int maxx = 0;
    _sizer->cellName2EquaivaID.clear();
    _sizer->cellName2EquivOrder.clear();
    _sizer->EquaivaID2cellNames.clear();
    for(auto lib : _ord_tech->getDB()->getLibs()) {
        for(auto master : lib->getMasters()) {
            auto dbmaster = master;
            auto equicCells = _ord_timing->equivCells(dbmaster);
            vector< odb::dbMaster* > valid_equiv_cells;
            for(auto equicCell : equicCells) {
                if(equicCell != nullptr) {
                    valid_equiv_cells.push_back(equicCell);
                }
            }
            if(valid_equiv_cells.empty()) {
                continue;
            }

            bool already_seen = false;
            for(auto equicCell : valid_equiv_cells) {
                if(_sizer->cellName2EquaivaID.count(equicCell->getName()) > 0) {
                    already_seen = true;
                    break;
                }
            }
            if(already_seen) {
                continue;
            }

            _sizer->EquaivaID2cellNames.push_back(vector< string >());
            for(unsigned order = 0; order < valid_equiv_cells.size(); ++order) {
                string cell_name = valid_equiv_cells[order]->getName();
                _sizer->cellName2EquaivaID.insert(make_pair(cell_name, maxx));
                _sizer->cellName2EquivOrder.insert(make_pair(cell_name, order));
                _sizer->EquaivaID2cellNames.back().push_back(cell_name);
            }
            maxx++;
        }
    }
    infile.close();
    if(!_sizer->mmmcOn) {
        for(unsigned i = 0; i < _sizer->libLibs.size(); ++i) {
            cout << "Parsing lib...     " << _sizer->libLibs[i] << endl;
            if(_sizer->libLibPath != "") {
                lib_parser(_sizer->libLibPath + "/" + _sizer->libLibs[i]);
            }
            else {
                lib_parser(_sizer->libLibs[i]);
            }
        }
    }
    else {
        for(unsigned corner = 0; corner < _sizer->mmmcLibLists.size();
            ++corner) {
            for(unsigned j = 0; j < _sizer->mmmcLibLists[corner].size(); ++j) {
                cout << "Parsing lib...     " << _sizer->mmmcLibLists[corner][j]
                     << endl;
                if(_sizer->libLibPath != "") {
                    lib_parser(_sizer->libLibPath + "/" +
                                   _sizer->mmmcLibLists[corner][j],
                               corner);
                }
                else {
                    lib_parser(_sizer->mmmcLibLists[corner][j], corner);
                }
            }
            _sizer->func2id.clear();
        }
    }

    assign_vt_groups();

    // _sizer->runOrdTO();
    // find_resize_slacks();
    // exit(0);
    readDesign_opensta(_sta);
    int t_corner = 0;
    std::map< string, list< LibCellInfo* > >::iterator it;
    for(it = _sizer->func_lib_cell_list[t_corner].begin();
        it != _sizer->func_lib_cell_list[t_corner].end(); ++it) {
        vector< LibCellInfo* > cap_vec;
        printf("Cell main type %s: \n", it->first.c_str());
        for(LibCellInfo* lib_cell_info : it->second) {
            double partial_order = 0;
            int partial_count = 0;
            auto db_master = _ord_design->getTech()->getDB()->findMaster(
                lib_cell_info->name.c_str());
            // lib_cell_info->isSequential = db_master->isSequential();
            // assert(_ord_design->isSequential(db_master) ==
            // lib_cell_info->isSequential);
            if(_ord_design->isSequential(db_master) || !db_master->isCore() ||
               db_master->getType() != odb::dbMasterType::CORE ||
               lib_cell_info->dontTouch) {
                lib_cell_info->dontTouch = true;
                _sizer->dontTouchCell.push_back(lib_cell_info->name);
            }
            cap_vec.push_back(lib_cell_info);
            for(auto& [id, pin] : lib_cell_info->pins) {
                auto m_term = db_master->findMTerm(pin.name.c_str());
                if(m_term == nullptr) {
                    string new_pin_name = pin.name + "[0]";
                    m_term = db_master->findMTerm(new_pin_name.c_str());
                }
                if(!m_term) {
                    throw std::runtime_error("Missing physical pin " +
                        lib_cell_info->name + "/" + pin.name);
                }
                sta::dbSta* sta = _ord_timing->getSta();
                sta::dbNetwork* network = sta->getDbNetwork();
                sta::Port* port = network->dbToSta(m_term);
                sta::LibertyPort* lib_port = network->libertyPort(port);
                if(!lib_port) {
                    continue;
                }
                sta::LibertyLibrary* lib = network->defaultLibertyLibrary();
                double slew_limit =
                    _sizer->_ckt->_ord_timing->getMaxSlewLimit(m_term) /
                    _sizer->time_unit;
                pin.maxTran = slew_limit;
                // if(fabs(slew_limit - 0.32) > 1e-3) {
                //     cout << "not equal to 0.32, slew limit " << slew_limit
                //          << endl;
                //     // exit(0);
                // }
                pin.capacitance = lib_port->capacitance();
                bool maxCapExist;
                float maxCap;
                lib_port->capacitanceLimit(sta::MinMax::max(), maxCap,
                                           maxCapExist);
                // lib_port->
                if(!maxCapExist)
                    lib->defaultMaxCapacitance(maxCap, maxCapExist);
                pin.maxCapacitance = maxCap;
                pin.maxCapacitance /= _sizer->cap_unit;
                pin.capacitance /= _sizer->cap_unit;
                if(pin.isInput) {
                    partial_order += pin.capacitance;
                    partial_count++;
                }
            }
            lib_cell_info->partial_order =
                partial_count > 0 ? partial_order / partial_count : 0.0;
            printf("Cell type %s, sum cap %f, cap cnt %d, ",
                   lib_cell_info->name.c_str(), partial_order, partial_count);
            std::cout << "lekage " << lib_cell_info->leakagePower << std::endl;
        }
        auto& list = _sizer->func_lib_cell_list[t_corner][it->first];
        list.sort([&](LibCellInfo* c1, LibCellInfo* c2) {
            return _sizer->compareEquivCellsForSizing(c1, c2);
        });
        std::sort(cap_vec.begin(), cap_vec.end(),
                  [&](LibCellInfo* c1, LibCellInfo* c2) {
                      return c1->partial_order < c2->partial_order;
                  });
        int i = 0;
        for(auto* lib_info : cap_vec) {
            lib_info->cap_size = i++;
        }
        _sizer->cap_lib_cell_vec[t_corner].insert({it->first, cap_vec});
    }
    // if(!_sizer->mmmcOn) {
    //     cout << "Parsing sdc...     " << _sizer->sdcFile << endl;
    //     sdc_parser(_sizer->sdcFile);
    // }
    // else {
    //     for(unsigned mode = 0; mode < _sizer->mmmcSdcList.size(); ++mode) {
    //         cout << "Parsing sdc...     " << _sizer->mmmcSdcList[mode] <<
    //         endl; sdc_parser(_sizer->mmmcSdcList[mode], mode);
    //     }
    // }
    assert(_sta);
    for(unsigned i = 0; i < g_pins.size(); ++i) {
        string cell_name = "NA";
        if(g_pins[i].owner != UINT_MAX) {
            cell_name = g_cells[g_pins[i].owner].name;
        }
        assert(g_pins[i].cap < 1e31);
        if(VERBOSE > 4)
            cout << "PINS --- " << i << " " << cell_name << "/"
                 << g_pins[i].name << " " << g_pins[i].lib_pin << endl;
    }

    if(VERBOSE > 4) {
        cout << "PI TEST----" << endl;
        for(unsigned mode = 0; mode < _sizer->numModes; ++mode) {
            for(unsigned i = 0; i < PIs.size(); ++i) {
                assert(g_pins[PIs[i]].name != "");
                // assert(_sizer->drivers[mode][PIs[i]] != "");
                cout << PIs[i] << " " << g_pins[PIs[i]].name << " ";
#ifdef DRIVER_CELL
                << _sizer->drivers[mode][PIs[i]] << " "
                << _sizer->driverInPins[mode][PIs[i]]
                << " "
#endif
                    cout
                << _sizer->inrtran[mode][PIs[i]] << " "
                << _sizer->inftran[mode][PIs[i]] << endl;
            }
        }
    }

    check_map = generateLibCellTable();

    assignLibCellTables(check_map);
    assignMaxTrans();
    assignLibPinId();

    for(map< string, unsigned >::iterator it = check_map.begin();
        it != check_map.end(); ++it) {
        if(VERBOSE > 1)
            cout << "CHECK MAP " << it->first << "---" << it->second << endl;
    }

    _sizer->RuntimeLimit = 3600 * (3 + ceil(g_cells.size() / 40000.));

    for(unsigned i = 0; i < g_cells.size(); ++i) {
        _sizer->init_sizes.push_back(g_cells[i].type);

        list< string > pin_list;
        for(unsigned j = 0; j < g_cells[i].inpins.size(); ++j) {
            pin_list.push_back(getFullPinName(g_pins[g_cells[i].inpins[j]]));
            // cout << g_pins[g_cells[i].inpins[j]].name << endl;
        }
        pin_list.sort();

        g_cells[i].inpins.clear();

        for(std::list< string >::iterator it = pin_list.begin();
            it != pin_list.end(); it++) {
            // cout << "IN PIN LIST " <<   (*it) << endl;
            assert(pin2id.count(*it));
            g_cells[i].inpins.push_back(pin2id[(*it)]);
        }

        list< string > pin_list2;
        for(unsigned j = 0; j < g_cells[i].outpins.size(); ++j) {
            pin_list2.push_back(getFullPinName(g_pins[g_cells[i].outpins[j]]));
        }
        pin_list2.sort();

        g_cells[i].outpins.clear();

        for(std::list< string >::iterator it = pin_list2.begin();
            it != pin_list2.end(); it++) {
            // cout << "OUT PIN LIST " <<   (*it) << endl;
            assert(pin2id.count(*it));
            g_cells[i].outpins.push_back(pin2id[(*it)]);
        }
    }

    if(MINIMUM) {
        // reset to min size / vt
        cout << "Reset to minimum size / vt ... " << endl;
        for(unsigned i = 0; i < g_cells.size(); ++i) {
            for(unsigned vt = 0; vt < _sizer->numVt; vt++) {
                if(g_cells[i].isDontTouch) {
                    continue;
                }
                LibCellInfo* new_lib_cell_info =
                    _sizer->getLibCellInfo(g_cells[i].main_lib_cell_id, 0,
                                           static_cast< cell_vtypes >(vt));
                if(new_lib_cell_info != NULL) {
                    g_cells[i].type = new_lib_cell_info->name;
                    g_cells[i].c_size = 0;
                    g_cells[i].c_vtype = static_cast< cell_vtypes >(vt);
                    g_cells[i].isChanged = 1;
                    for(unsigned j = 0; j < g_cells[i].inpins.size(); j++) {
                        g_pins[g_cells[i].inpins[j]].cap =
                            new_lib_cell_info
                                ->pins[g_pins[g_cells[i].inpins[j]].lib_pin]
                                .capacitance;
                    }
                    break;
                }
            }
        }
    }
    if(MAXIMUM) {
        // reset to min size / vt
        cout << "Reset to MAXMUM size / vt ... " << endl;
        for(unsigned i = 0; i < g_cells.size(); ++i) {
            if(g_cells[i].isDontTouch) {
                continue;
            }
            for(unsigned vt = 0; vt < _sizer->numVt; vt++) {
                int main_id = g_cells[i].main_lib_cell_id;
                LibCellInfo* new_lib_cell_info = _sizer->getLibCellInfo(
                    main_id,
                    _sizer->main_lib_cell_tables[0][main_id]
                            ->lib_vt_size_table.size() -
                        1,
                    static_cast< cell_vtypes >(vt));
                if(new_lib_cell_info != NULL) {
                    g_cells[i].type = new_lib_cell_info->name;
                    g_cells[i].c_size = 0;
                    g_cells[i].c_vtype = static_cast< cell_vtypes >(vt);
                    for(unsigned j = 0; j < g_cells[i].inpins.size(); j++) {
                        g_pins[g_cells[i].inpins[j]].cap =
                            new_lib_cell_info
                                ->pins[g_pins[g_cells[i].inpins[j]].lib_pin]
                                .capacitance;
                    }
                    break;
                }
            }
        }
    }
    if(_sizer->mmmcOn && _sizer->numCorners > 1) {
        cout << "copy nets to other corner" << endl;
        for(unsigned corner = 1; corner < _sizer->numCorners; ++corner) {
            cout << "copy to corner " << corner << endl;
            for(unsigned i = 0; i < g_nets[0].size(); ++i) {
                g_nets[corner][i] = g_nets[0][i];
            }
        }
    }

    for(unsigned corner = 0; corner < _sizer->numCorners; ++corner) {
        if(!_sizer->noSPEF) {
            if(_sizer->mmmcOn)
                cout << "Parsing spef...    " << _sizer->mmmcSpefList[corner]
                     << " for corner " << corner << endl;
            else
                cout << "Parsing spef...    " << endl;

            readSpef_opensta(_sta);

            node2id.clear();
        }

        for(unsigned i = 0; i < g_nets[corner].size(); ++i) {
            // g_nets[corner][i].cap =
            //     g_nets[corner][i].cap;  //* 1e-12 / _sizer->cap_unit

            if(VERBOSE > 4)
                cout << "CORNER " << corner << " NETS --- " << i << " "
                     << g_nets[corner][i].name << endl;

            vector< SUB_NODE >* subNodeVecPtr = &g_nets[corner][i].subNodeVec;
            std::vector< SUB_NODE >::iterator subNodeIter;
            int sink_num = 0;
            for(auto& sn : g_nets[corner][i].subNodeVec) {
                if(sn.isSink) {
                    assert(pin2id.count(sn.pin_name));
                    sn.pinId = pin2id[sn.pin_name];
                    g_pins[sn.pinId].spef_pin = sn.id;
                }
                sink_num += sn.isSink;
            }
            list< string > pin_list2;
            for(unsigned j = 0; j < g_nets[corner][i].outpins.size(); ++j) {
                pin_list2.push_back(
                    getFullPinName(g_pins[g_nets[corner][i].outpins[j]]));
            }
            pin_list2.sort();
            if(sink_num != g_nets[corner][i].outpins.size()) {
                printf("Net %s has %d sinks, but %zu outpins\n",
                       g_nets[corner][i].name.c_str(), sink_num,
                       g_nets[corner][i].outpins.size());
            }
            g_nets[corner][i].outpins.clear();

            for(std::list< string >::iterator it = pin_list2.begin();
                it != pin_list2.end(); it++) {
                // cout << "OUT PIN LIST " <<   (*it) << endl;
                assert(pin2id.count(*it));
                g_nets[corner][i].outpins.push_back(pin2id[(*it)]);
                // cout << "NETS --- " << i << " " << g_nets[corner][i].name <<
                // "OUT PIN LIST " <<   (*it) << endl;
            }
        }
    }
}

// pankit 01/25/2013 - assign lib_pin_id for a pin (doesnt change even when type
// or size id changes)
//
// need to be accelerate
void Circuit::assignLibPinId() {
    unsigned corner = 0;
    vector< PIN >::iterator pin_iter;
    map< string, unsigned >::iterator temp_iter;

    for(pin_iter = g_pins.begin(); pin_iter != g_pins.end(); ++pin_iter) {
        PIN* pin = &(*pin_iter);
        if(pin->owner != UINT_MAX) {
            CELL& cell = g_cells[pin->owner];
            // cout << pin->name << " " << pin2id[cell.name+"/"+pin->name] << "
            // " << pin->owner << endl;
            // Resize the rdelay/fdelay vector size
            pin->rdelay.resize(cell.outpins.size(), 0.0);
            pin->fdelay.resize(cell.outpins.size(), 0.0);
            pin->bb_checked_delay.resize(cell.outpins.size(), false);
            auto lib_cell_iter = _sizer->libs[corner].find(cell.type);
            if(lib_cell_iter == _sizer->libs[corner].end()) {
                cell.isDontTouch = true;
                cell.isChanged = 0;
                continue;
            }
            LibCellInfo* lib_cell_info = &(lib_cell_iter->second);
            if((temp_iter = lib_cell_info->lib_pin2id_map.find(pin->name)) !=
               lib_cell_info->lib_pin2id_map.end()) {
                pin->lib_pin = temp_iter->second;
                pin->cap = lib_cell_info->pins[pin->lib_pin].capacitance;
                assert(pin->cap < 1e31);
                // cout << "LIBPIN " << cell.name << "--" << pin->name <<"/" <<
                // pin->lib_pin << endl;
                // cout << lib_cell_info->pins[pin->lib_pin] ;
            }
            else if(pin->name.find("]") != std::string::npos) {
                string new_pin_name = pin->name.substr(0, pin->name.find("["));
                temp_iter = lib_cell_info->lib_pin2id_map.find(new_pin_name);
                if(temp_iter == lib_cell_info->lib_pin2id_map.end()) {
                    cout << "Error: pin " << pin->name << " not found in cell "
                         << cell.type << endl;
                    assert(0);
                }
                pin->lib_pin = temp_iter->second;
                pin->cap = lib_cell_info->pins[pin->lib_pin].capacitance;
                // assert(pin->cap < 1e31);
            }
            else {
                cout << "Error: pin " << pin->name << " not found in cell "
                     << cell.type << endl;
                assert(0);
            }
        }
        else {
            // cout << pin->name << " " << pin2id[pin->name] << " " <<
            // pin->owner << endl;
        }
    }

    cout << "END OF PIN MAPPING" << endl;

    for(unsigned i = 0; i < g_cells.size(); ++i) {
        // LibCellInfo* lib_cell_info = _sizer->getLibCellInfo(g_cells[i]);

        if(g_cells[i].outpins.size() != 0) {
            g_cells[i].outpin = g_cells[i].outpins[0];
        }

        string cellInst, master;
        // dont_touch cell
        master = g_cells[i].type;
        cellInst = g_cells[i].name;
        // if(VERBOSE >= 200)
        //     cout << "INST " << i << " " << cellInst << " " << master << endl;
        for(int j = 0; j < _sizer->dontTouchCell.size(); j++) {
            if(_sizer->dontTouchCell[j] == master) {
                g_cells[i].isDontTouch = true;
                if(VERBOSE >= 4)
                    cout << "LIST DONT TOUCH " << g_cells[i].name << " "
                         << g_cells[i].type << endl;
            }
        }

        for(int j = 0; j < _sizer->dontTouchInst.size(); j++) {
            if(_sizer->dontTouchInst[j] == cellInst) {
                g_cells[i].isDontTouch = true;
                if(VERBOSE >= 4)
                    cout << "LIST DONT TOUCH " << g_cells[i].name << " "
                         << g_cells[i].type << endl;
            }
        }
        LibCellInfo* lib_cell_info =
            _sizer->libs[corner].count(g_cells[i].type)
                ? &(_sizer->libs[corner].find(g_cells[i].type)->second)
                : nullptr;
        if(lib_cell_info != NULL) {
            if(lib_cell_info->isSequential) {
                CELL& cell = g_cells[i];
                cell.isFF = true;

                if(NO_SEQ_OPT) {
                    cell.isDontTouch = true;
                }

                FFs.push_back(i);

                for(unsigned j = 0; j < cell.inpins.size(); ++j) {
                    PIN* pin = &g_pins[cell.inpins[j]];

                    if(lib_cell_info->pins[pin->lib_pin].isClock) {
                        string pin_name = cell.name + "/" + pin->name;
                        assert(pin2id.count(pin_name));
                        cell.clock_pin = pin2id[pin_name];
                    }
                    if(lib_cell_info->pins[pin->lib_pin].isData) {
                        string pin_name = cell.name + "/" + pin->name;
                        assert(pin2id.count(pin_name));
                        cell.data_pin = pin2id[pin_name];
                    }
                }

                if(g_cells[i].clock_pin == UINT_MAX) {
                    cout << "WARNING: " << cell.type
                         << " is a sequential cell, but has no clock pin "
                         << endl;
                    cell.isDontTouch = true;
                    continue;
                }

                if(g_cells[i].data_pin == UINT_MAX) {
                    cout << "WARNING: " << cell.type
                         << " is a sequential cell, but has no data pin "
                         << endl;
                    cell.isDontTouch = true;
                    continue;
                }

                unsigned pin_index = UINT_MAX;

                if(g_pins[g_cells[i].clock_pin].net != UINT_MAX) {
                    pin_index =
                        g_nets[corner][g_pins[g_cells[i].clock_pin].net].inpin;
                }
                else {
                    cout << "WARNING: no net for clock pin " << cell.type << " "
                         << cell.name << " "
                         << g_pins[g_cells[i].clock_pin].name << endl;
                }

                if(pin_index != UINT_MAX && NO_CLKBUF_OPT) {
                    set< bool > visited;

                    while(!g_pins[pin_index].isPI) {
                        if(visited.count(pin_index)) {
                            // cout << "The pin is already visited!" << endl;
                            break;
                        }
                        visited.insert(pin_index);
                        // visited[pin_index] = true;

                        if(g_cells[g_pins[pin_index].owner].isFF) {
                            // cout << "Found a sequential cell!" << endl;
                            break;
                        }
                        g_cells[g_pins[pin_index].owner].isClockCell = true;
                        g_cells[g_pins[pin_index].owner].isDontTouch = true;

                        if(g_cells[g_pins[pin_index].owner].inpins.size() ==
                           0) {
                            cout << "Input pin size is zero " << endl;
                            break;
                        }
                        else {
                            if(g_cells[g_pins[pin_index].owner].inpins[0] ==
                               UINT_MAX) {
                                cout << "First input pin is invalid " << endl;
                                break;
                            }
                            else if(g_pins[g_cells[g_pins[pin_index].owner]
                                               .inpins[0]]
                                        .net == UINT_MAX) {
                                cout << "Input net is invalid" << endl;
                                break;
                            }
                        }
                        if(VERBOSE >= 4)
                            cout << "CLOCK CELL DONT TOUCH "
                                 << g_cells[g_pins[pin_index].owner].name << " "
                                 << g_cells[g_pins[pin_index].owner].type << " "
                                 << g_nets
                                        [corner]
                                        [g_pins[g_cells[g_pins[pin_index].owner]
                                                    .inpins[0]]
                                             .net]
                                            .name
                                 << " "
                                 << g_nets
                                        [corner]
                                        [g_pins[g_cells[g_pins[pin_index].owner]
                                                    .inpins[0]]
                                             .net]
                                            .inpin
                                 << endl;

                        pin_index =
                            g_nets[corner]
                                  [g_pins[g_cells[g_pins[pin_index].owner]
                                              .inpins[0]]
                                       .net]
                                      .inpin;
                        if(pin_index == UINT_MAX) {
                            break;
                        }
                    }
                }
            }

            // if(lib_cell_info->footprint == "0" ||
            //    lib_cell_info->footprint == "1") {
            //     g_cells[i].isDontTouch = true;
            //     if(VERBOSE >= 1)
            //         cout << "TIE DONT TOUCH " << g_cells[i].name << " "
            //              << g_cells[i].type << endl;
            // }
        }
        else {
            if(VERBOSE >= 4)
                cout << "BLACKBOX INST " << i << " " << cellInst << " "
                     << master << endl;
            // treat blackboxes
            //
            for(unsigned j = 0; j < g_cells[i].inpins.size(); ++j) {
                g_pins[g_cells[i].inpins[j]].isPO = true;
                POs.push_back(g_cells[i].inpins[j]);
            }

            for(unsigned j = 0; j < g_cells[i].outpins.size(); ++j) {
                g_pins[g_cells[i].outpins[j]].isPI = true;
                PIs.push_back(g_cells[i].outpins[j]);
            }
        }
    }
}

void Circuit::assignMaxTrans() {
    vector< CELL >::iterator iter;
    for(iter = g_cells.begin(); iter != g_cells.end(); ++iter) {
        CELL* cell = &(*iter);

        for(unsigned i = 0; i < _sizer->numCorners; ++i) {
            if(_sizer->libs[i].find(cell->type) == (_sizer->libs[i].end())) {
                // printf("Error : cannot find lib cell info for %s\n",
                //        cell->name.c_str());
                cell->max_tran.push_back(_sizer->maxTran[i]);
                continue;
            }
            LibCellInfo* lib_cell = &(_sizer->libs[i].find(cell->type)->second);
            // LibCellInfo* lib_cell = _sizer->getLibCellInfo(*cell, i);

            if(lib_cell == NULL) {
                printf("Error : cannot find lib cell info for %s\n",
                       cell->name.c_str());
                cell->max_tran.push_back(_sizer->maxTran[i]);
            }
            else {
                if(lib_cell->max_tran != DBL_MAX) {
                    cell->max_tran.push_back(lib_cell->max_tran);
                }
                else {
                    cell->max_tran.push_back(_sizer->maxTran[i]);
                }
            }
        }
    }
}

// pankit 01/23/2013
//
void Circuit::assignLibCellTables(map< string, unsigned > check_map) {
    vector< CELL >::iterator iter;
    map< string, unsigned >::iterator temp_it;
    for(temp_it = check_map.begin(); temp_it != check_map.end(); ++temp_it) {
        // cout << "CHECK MAP " << temp_it->first << " " << temp_it->second <<
        // endl;
    }

    for(iter = g_cells.begin(); iter != g_cells.end(); ++iter) {
        CELL* cell = &(*iter);
        if(_sizer->libs[0].find(cell->type) == _sizer->libs[0].end()) {
            continue;
        }
        LibCellInfo* lib_cell = &(_sizer->libs[0].find(cell->type)->second);

        if(lib_cell == NULL) {
            continue;
        }
        if(!lib_cell->isVtCandidate()) {
            cell->isDontTouch = true;
            continue;
        }
        string main_cell_type = lib_cell->footprint;
        cell->c_size = lib_cell->c_size;
        if(VERBOSE >= 4) {
            printf("instance : %s, inital cell_name %s, inital size : %d\n",
                   cell->name.c_str(), lib_cell->name.c_str(), cell->c_size);
        }

        if((temp_it = check_map.find(main_cell_type)) != check_map.end()) {
            cell->main_lib_cell_id = (int)temp_it->second;
            // cout << "CELL TABLE " << cell->name << " " << cell->type << " "
            // << main_cell_type << " " << cell->main_lib_cell_id << " " <<
            // cell->c_vtype << " " << cell->c_size << endl;
        }
    }
}

// pankit 01/22/2013 - generate a 2D table for each type excluding the vtype and
// size.
// For example for a cell ms01XZZ will belong to the table for ms01 having size
// as rows and
// vtype as colums. X is the vtype and ZZ is the column
//
map< string, unsigned > Circuit::generateLibCellTable() {
    map< string, unsigned > check_map;

    // Instances share a table index across corners, even when a corner
    // excludes every candidate in a family.
    for(const auto& corner_libs : _sizer->libs) {
        for(const auto& entry : corner_libs) {
            const auto& lib_cell = entry.second;
            if(VERBOSE >= 4)
                report_cell(lib_cell);
            if(lib_cell.isVtCandidate()) {
                check_map.try_emplace(lib_cell.footprint, check_map.size());
            }
        }
    }

    for(unsigned corner = 0; corner < _sizer->numCorners; ++corner) {
        auto& tables = _sizer->main_lib_cell_tables[corner];
        tables.resize(check_map.size());
        for(const auto& [footprint, id] : check_map) {
            auto* table = new LibCellTable;
            table->name = footprint;
            createLibCellTable(*table, corner);
            tables[id] = table;
        }
    }

    return check_map;
}

void Circuit::assign_vt_groups() {
    // Each corner reads its own Liberty files, so the library names -- and
    // therefore the axis -- are per corner. The group count must agree across
    // corners: the VT index is per cell but the table width is global.
    int resolved = 0;
    for(unsigned corner = 0; corner < _sizer->libs.size(); ++corner) {
        std::vector< VtLibraryCell > observations;
        observations.reserve(_sizer->libs[corner].size());
        for(const auto& name_cell : _sizer->libs[corner]) {
            VtLibraryCell obs;
            obs.libname = name_cell.second.libname;
            obs.leakage = name_cell.second.leakagePower;
            obs.is_macro = name_cell.second.isMacro;
            obs.is_memory = name_cell.second.isMemory;
            obs.is_pad = name_cell.second.isPad;
            obs.is_interface_timing = name_cell.second.isInterfaceTiming;
            obs.has_core_master = name_cell.second.hasCoreMaster;
            obs.is_dont_use = name_cell.second.isDontUseLib;
            obs.is_physical_or_tie = name_cell.second.isPhysicalOrTie;
            obs.has_timing_arcs = name_cell.second.hasTimingArcs;
            obs.is_special_power_cell = name_cell.second.isSpecialPowerCell;
            observations.push_back(std::move(obs));
        }
        if(observations.empty()) {
            continue;
        }

        const VtGroups groups = derive_vt_groups_from_cells(observations, f + 1);
        for(auto& name_cell : _sizer->libs[corner]) {
            name_cell.second.c_vtype = static_cast< cell_vtypes >(
                groups.vt_of(name_cell.second.libname));
        }
        if(groups.rank.empty()) {
            continue;
        }

        if(resolved != 0 && resolved != groups.count) {
            throw std::runtime_error(
                "corners disagree on the number of threshold-voltage "
                "libraries; every corner must describe the same cell set");
        }
        resolved = groups.count;

        printf("Derived %d threshold-voltage group(s) for corner %u:\n",
               groups.count, corner);
        for(const auto& lib_rank : groups.rank) {
            printf("  vt %d (slowest first): %s\n", lib_rank.second,
                   lib_rank.first.c_str());
        }
    }
    if(resolved != 0) {
        _sizer->numVt = resolved;
    }
}

// may have a bug
// pankit 01/22/2013
void Circuit::createLibCellTable(LibCellTable& lib_cell_table,
                                 unsigned corner) {
    const auto& families = _sizer->func_lib_cell_list[corner];
    const auto family_it = families.find(lib_cell_table.name);
    if(family_it == families.end() || family_it->second.empty()) {
        printf("Warning: Cell %s has no candidate cell!\n",
               lib_cell_table.name.c_str());
        return;
    }
    const auto& candidate_list = family_it->second;
    // If multiple equivalent cells exist, use the configured candidate order.
    std::map< DriveKey, int > lib_cell_size_index;
    printf("sort by %s candidate_cell_info->name list: ",
           _sizer->equivCellSortModeName().c_str());

    // Drive identity and VT both come from Liberty -- area plus leakage rank
    // for the drive, the source library for the threshold -- so the VT
    // variants of one drive share a size row without parsing a cell name.
    const std::vector< LibCellInfo* > candidates(candidate_list.begin(),
                                                 candidate_list.end());
    std::vector< FamilyCell > family;
    family.reserve(candidates.size());
    for(unsigned i = 0; i < candidates.size(); ++i) {
        FamilyCell entry;
        entry.libname = candidates[i]->libname;
        entry.area = candidates[i]->area;
        entry.leakage = candidates[i]->leakagePower;
        family.push_back(entry);
    }
    const std::vector< DriveKey > drive_keys = derive_drive_keys(family);

    for(unsigned i = 0; i < candidates.size(); ++i) {
        LibCellInfo* candidate_cell_info = candidates[i];
        cout << candidate_cell_info->name << "/"
             << candidate_cell_info->leakagePower << " ";

        const int vt = static_cast< int >(candidate_cell_info->c_vtype);
        if(vt < 0 || vt >= _sizer->numVt) {
            printf("\nWarning: Cell %s has no derived VT group; skipping\n",
                   candidate_cell_info->name.c_str());
            continue;
        }

        const DriveKey& drive = drive_keys[i];
        std::map< DriveKey, int >::iterator size_iter =
            lib_cell_size_index.find(drive);
        if(size_iter == lib_cell_size_index.end()) {
            const int c_size = lib_cell_table.lib_vt_size_table.size();
            vector< LibCellInfo* > lib_size_table;
            lib_size_table.resize(_sizer->numVt, nullptr);
            lib_cell_table.lib_vt_size_table.push_back(lib_size_table);
            size_iter = lib_cell_size_index.emplace(drive, c_size).first;
        }
        // Register every VT variant under the same size row so that
        // cell_retype() can swap VT; without this the other slots stay
        // NULL and every lookup for them fails silently.
        candidate_cell_info->c_size = size_iter->second;
        lib_cell_table.lib_vt_size_table[size_iter->second][vt] =
            candidate_cell_info;
    }
    printf("\n");
    // cout << "-------------------" << endl;

    // test
    if(VERBOSE >= 1) {
        cout << "LIB CELL TABLE " << lib_cell_table.name
             << " #SIZE = " << lib_cell_table.lib_vt_size_table.size()
             << " #VT = ";
        if(lib_cell_table.lib_vt_size_table.size() != 0) {
            cout << lib_cell_table.lib_vt_size_table[0].size() << endl;
        }
        else {
            cout << " 0 " << endl;
        }

        for(unsigned i = 0; i < lib_cell_table.lib_vt_size_table.size(); ++i) {
            for(unsigned j = 0; j < lib_cell_table.lib_vt_size_table[i].size();
                ++j) {
                if(lib_cell_table.lib_vt_size_table[i][j] != NULL) {
                    cout << "SIZE/VT " << i << "/" << j << " : "
                         << lib_cell_table.lib_vt_size_table[i][j]->name
                         << endl;
                }
            }
        }
    }
}

void Circuit::Print_Stats() {
    unsigned corner = 0;
    cout << endl << "--------------------------------------------" << endl;
    cout << "NumCells  : " << setw(7) << g_cells.size() << "\t";
    cout << "NumFFs    : " << setw(7) << FFs.size() << endl;
    cout << "NumNets   : " << setw(7) << g_nets[corner].size() << "\t";
    cout << "NumPins   : " << setw(7) << g_pins.size() << endl;
    cout << "NumPIs    : " << setw(7) << PIs.size() << "\t";
    cout << "NumPOs    : " << setw(7) << POs.size() << endl;
    cout << "NumPCells : " << setw(7) << g_phy_cells.size() << endl;
    cout << "--------------------------------------------" << endl << endl;
    cout << "Sanity check..." << endl;

    for(unsigned i = 0; i < g_nets[corner].size(); i++) {
        if(g_nets[corner][i].inpin == UINT_MAX) {
            cout << "ERROR: floating input in net " << g_nets[corner][i].name
                 << endl;
        }
        for(unsigned j = 0; j < g_nets[corner][i].outpins.size(); j++) {
            if(g_nets[corner][i].outpins[j] == UINT_MAX) {
                cout << "ERROR: floating output in net "
                     << g_nets[corner][i].name << endl;
            }
        }
    }

    cout << " done." << endl;

    for(unsigned mode = 0; mode < _sizer->numModes; ++mode) {
        if(_sizer->power_clk_period[mode] == 0.0) {
            _sizer->power_clk_period[mode] = _sizer->clk_period[mode];
        }

        if(GUARD_BAND != 0) {
            _sizer->clk_period[mode] += GUARD_BAND;
        }
        else {
            _sizer->clk_period[mode] *= (100 - DIFFICULTY) * 0.01;
        }
        cout << "At mode " << mode << ", clock " << _sizer->clk_name[mode]
             << " connected to port " << _sizer->clk_port[mode]
             << " has period " << _sizer->clk_period[mode] << endl;
    }
    for(unsigned corner = 0; corner < _sizer->numCorners; ++corner) {
        if(MAX_TRAN_CONST != 0) {
            _sizer->maxTran[corner] = MAX_TRAN_CONST;
        }
        cout << "At corner " << corner
             << ", the default max transition defined is "
             << _sizer->maxTran[corner] << endl;
    }
}

void Circuit::sdc_converter(string filename) {
    char Commands[250];
    sprintf(Commands, "%s %s", SDC_CONVERT_TCL, filename.c_str());
    cout << Commands << endl;
    ;
    system(Commands);
}

// Example function that uses Circuit class to parse the given ISPD-12 sdc
// file. The extracted data is simply printed out in this example.
void Circuit::sdc_parser(string filename, unsigned mode) {
    char sdc_filename[250];

    sprintf(sdc_filename, "%s", filename.c_str());
    cout << "SDC " << sdc_filename << endl;

    // sdc_converter(filename);
    is.open(filename);
    bool valid = read_clock(_sizer->clk_name[mode], _sizer->clk_port[mode],
                            _sizer->clk_period[mode]);
    // assert(valid);

    // TODO:
    //  _sizer->indelays[mode][portName] = delay;

    // cout << "Driver Info " << portName << " " << driverSize << " "
    //         << inputTransitionRise << " " << inputTransitionFall
    //         << endl;

    // unsigned corner = 0;
    // LibCellInfo& lib_cell =
    //     _sizer->libs[corner].find(driverSize)->second;

    // //         // JLTimingArc: add driverOutPin info
    // std::map< unsigned, LibPinInfo >::iterator it;
    // for(it = lib_cell.pins.begin(); it != lib_cell.pins.end(); ++it)
    // {
    //     if((it->second).isInput == true) {
    //         driverInPin = lib_cell.lib_pin2id_map[(it->second).name];
    //     }
    //     if((it->second).isOutput == true) {
    //         driverOutPin =
    //         lib_cell.lib_pin2id_map[(it->second).name];
    //     }
    // }

    // _sizer->inrtran[mode].insert(std::pair< unsigned, double >(
    //     pin2id[portName], inputTransitionRise));
    // _sizer->inftran[mode].insert(std::pair< unsigned, double >(
    //     pin2id[portName], inputTransitionFall));
    // _sizer->outdelays[mode][portName] = delay;
    // g_pins[pin2id[portName]].cap = load;
    is.close();
}

void Circuit::report_cell(LibCellInfo cell) {
    cout << "Library cell " << cell.name << ": " << endl;

    cout << "Vt: " << cell.c_vtype << endl;
    cout << "Footprint: " << cell.footprint << endl;
    cout << "Leakage power: " << cell.leakagePower << endl;
    cout << "Area: " << cell.area << endl;
    cout << "Sequential? " << (cell.isSequential ? "yes" : "no") << endl;
    cout << "Dont-touch? " << (cell.dontTouch ? "yes" : "no") << endl;

    cout << "Cell has " << cell.pins.size() << " pins: " << endl;
    std::map< unsigned, LibPinInfo >::iterator it;
    for(it = cell.pins.begin(); it != cell.pins.end(); ++it) {
        cout << it->second << endl;
    }

    cout << "Cell has " << cell.timingArcs.size() << " timing arcs: " << endl;
    std::map< unsigned, LibTimingInfo >::iterator ite;
    for(ite = cell.timingArcs.begin(); ite != cell.timingArcs.end(); ++ite) {
        cout << ite->second << endl;
    }
    cout << "Cell has " << cell.powerTables.size() << " power tables: " << endl;
    std::map< unsigned, LibPowerInfo >::iterator iter;
    for(iter = cell.powerTables.begin(); iter != cell.powerTables.end();
        ++iter) {
        cout << iter->second << endl;
    }

    cout << "End of cell " << cell.name << endl << endl;
}

bool is_special_char(char c) {
    // static const char specialChars[] = {'(', ')', ',', ':', ';', '/', '#',
    // '[', ']', '{', '}', '*', '\"', '\\'} ;
    static const char specialChars[] = {',', '\"', '\\', ';', '(', ')', ':',
                                        '{', '}',  '/',  '[', ']', '*', '#'};

    for(unsigned i = 0; i < sizeof(specialChars); ++i) {
        if(c == specialChars[i])
            return true;
    }

    return false;
}

// Read the next line and return it as a list of tokens skipping white space and
// special characters
// The return value indicates success/failure.

bool Circuit::read_module(string& moduleName) {
    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    while(valid) {
        if(tokens.size() == 2 && tokens[0] == "module") {
            moduleName = tokens[1];
            break;
        }
        valid = read_line_as_tokens(is, tokens);
    }

    // Read and skip the port names in the module definition
    // until we encounter the tokens {"Start", "PIs"}
    while(valid &&
          !(tokens.size() == 2 && tokens[0] == "Start" && tokens[1] == "PIs")) {
        valid = read_line_as_tokens(is, tokens);
        assert(valid);
    }

    return valid;
}

bool Circuit::read_primary_input(string& primaryInput) {
    primaryInput = "";

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() == 2);

    if(valid && tokens[0] == "input") {
        primaryInput = tokens[1];
    }
    else {
        assert(tokens[0] == "Start" && tokens[1] == "POs");
        return false;
    }

    return valid;
}

bool Circuit::read_primary_output(string& primaryOutput) {
    primaryOutput = "";

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() == 2);

    if(valid && tokens[0] == "output") {
        primaryOutput = tokens[1];
    }
    else {
        assert(tokens[0] == "Start" && tokens[1] == "wires");
        return false;
    }

    return valid;
}

bool Circuit::read_wire(string& wire) {
    wire = "";

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() == 2);

    if(valid && tokens[0] == "wire") {
        wire = tokens[1];
    }
    else {
        assert(tokens[0] == "Start" && tokens[1] == "cells");
        return false;
    }

    return valid;
}

bool Circuit::read_cell_inst(
    string& cellType, string& cellInstName,
    vector< std::pair< string, string > >& pinNetPairs) {
    cellType = "";
    cellInstName = "";
    pinNetPairs.clear();

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);

    if(tokens.size() == 1) {
        assert(tokens[0] == "endmodule");
        return false;
    }

    assert(
        tokens.size() >=
        4);  // We should have cellType, instName, and at least one pin-net pair

    cellType = tokens[0];
    cellInstName = tokens[1];

    for(unsigned i = 2; i < tokens.size() - 1; i += 2) {
        assert(tokens[i][0] == '.');  // pin names start with '.'
        string pinName =
            tokens[i].substr(1);  // skip the first character of tokens[i]

        pinNetPairs.push_back(std::make_pair(pinName, tokens[i + 1]));
    }

    return valid;
}

// Read clock definition
// Return value indicates if the last read was successful or not.
bool Circuit::read_clock(string& clockName, string& clockPort, double& period) {
    clockName = "";
    clockPort = "";
    period = 0.0;

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    double uncertainty = 0.0;

    while(valid) {
        if(tokens.size() == 10 && tokens[0] == "create_clock" &&
           tokens[3] == "-name") {
            clockName = tokens[4];

            assert(tokens[5] == "-period");
            period = std::atof(tokens[6].c_str());
            assert(tokens[7] == "-waveform");
            // FIXME:

            assert(tokens[1] == "get_ports");
            clockPort = tokens[2];
        }

        if(tokens.size() == 5 && tokens[0] == "set_clock_uncertainty") {
            uncertainty = std::atof(tokens[2].c_str());
        }

        if(tokens.size() == 2 && tokens[0] == "input" &&
           tokens[1] == "delays") {
            // period = period - uncertainty;
        }
        if(tokens.size() == 3 && tokens[0] == "set_ideal_network" &&
           tokens[1] == "get_ports") {
            // period = period - uncertainty;
        }
        if(tokens.size() == 3 && tokens[0] == "set_input_transition" &&
           tokens[2] == "all_inputs") {
            // period = period - uncertainty;
        }
        valid = read_line_as_tokens(is, tokens);
    }

    // Skip the next comment line to prepare for the next stage
    // bool valid2 = read_line_as_tokens (is, tokens) ;
    // assert (valid2) ;
    // assert(tokens.size() == 2);
    // assert(tokens[0] == "input" && tokens[1] == "delays");

    return valid;
}

// Read input delay
// Return value indicates if the last read was successful or not.
bool Circuit::read_input_delay(string& portName, double& delay) {
    portName = "";
    delay = 0.0;

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() >= 2);

    if(valid && tokens[0] == "set_input_delay") {
        assert(tokens.size() == 6 || tokens.size() == 7);

        delay = std::atof(tokens[1].c_str());

        assert(tokens[2] == "get_ports");

        portName = tokens[3];

        if(tokens.size() == 6) {
            assert(tokens[4] == "-clock");
        }
        else {
            portName = portName + "[" + tokens[4] + "]";
            assert(tokens[5] == "-clock");
        }
    }
    else {
        assert(tokens.size() == 2);
        assert(tokens[0] == "input" && tokens[1] == "drivers");

        return false;
    }

    return valid;
}

// Read output delay
// Return value indicates if the last read was successful or not.
bool Circuit::read_output_delay(string& portName, double& delay) {
    portName = "";
    delay = 0.0;

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() >= 2);

    if(valid && tokens[0] == "set_output_delay") {
        assert(tokens.size() == 6 || tokens.size() == 7);

        delay = std::atof(tokens[1].c_str());

        assert(tokens[2] == "get_ports");

        portName = tokens[3];

        if(tokens.size() == 6) {
            assert(tokens[4] == "-clock");
        }
        else {
            portName = portName + "[" + tokens[4] + "]";
            assert(tokens[5] == "-clock");
        }
    }
    else {
        assert(tokens.size() == 2);
        assert(tokens[0] == "output" && tokens[1] == "loads");
        return false;
    }

    return valid;
}

// Read driver info for the input port
// Return value indicates if the last read was successful or not.
bool Circuit::read_driver_info(string& inPortName, string& driverSize,
                               string& driverPin, double& inputTransitionFall,
                               double& inputTransitionRise) {
    inPortName = "";
    driverSize = "";
    driverPin = "";
    inputTransitionFall = 0.0;
    inputTransitionRise = 0.0;

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() >= 2);

    if(valid && tokens[0] == "set_driving_cell") {
        assert(tokens.size() == 11 || tokens.size() == 12);
        assert(tokens[1] == "-lib_cell");

        driverSize = tokens[2];

        assert(tokens[3] == "-pin");
        driverPin = tokens[4];

        assert(tokens[5] == "get_ports");
        inPortName = tokens[6];

        if(tokens.size() == 11) {
            assert(tokens[7] == "-input_transition_fall");
            inputTransitionFall = std::atof(tokens[8].c_str());

            assert(tokens[9] == "-input_transition_rise");
            inputTransitionRise = std::atof(tokens[10].c_str());
        }
        else {
            inPortName = inPortName + "[" + tokens[7] + "]";
            assert(tokens[8] == "-input_transition_fall");
            inputTransitionFall = std::atof(tokens[9].c_str());

            assert(tokens[10] == "-input_transition_rise");
            inputTransitionRise = std::atof(tokens[11].c_str());
        }
    }
    else {
        assert(tokens.size() == 2);
        assert(tokens[0] == "output" && tokens[1] == "delays");

        return false;
    }

    return valid;
}

// Read output load
// Return value indicates if the last read was successful or not.
bool Circuit::read_output_load(string& outPortName, double& load) {
    outPortName = "";
    load = 0.0;

    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    if(valid && tokens[0] == "set_load") {
        assert(tokens.size() == 5 || tokens.size() == 6);

        assert(tokens[1] == "-pin_load");
        load = std::atof(tokens[2].c_str());

        assert(tokens[3] == "get_ports");
        outPortName = tokens[4];
        if(tokens.size() == 6) {
            outPortName = outPortName + "[" + tokens[5] + "]";
        }
    }
    else {
        assert(!valid);
        return false;
    }

    return valid;
}

// Read timing info for the next pin
// Return value indicates if the last read was successful or not.
bool Circuit::read_pin_timing(string& cellInst, string& pin, double& riseSlack,
                              double& fallSlack, double& riseTransition,
                              double& fallTransition) {
    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    assert(valid);
    assert(tokens.size() >= 2);

    if(tokens[0] == "port" && tokens[1] == "timing") {
        // The next section (port timing) will start after this point
        tokens.clear();
        return false;
    }
    else {
        if(tokens.size() != 6) {
            // cout << "token size : "<< tokens.size() <<endl;
            // for(unsigned i=0 ; i<tokens.size() ; i++)
            //    cout << tokens[i] << " ";
        }

        assert(tokens.size() == 6);
        cellInst = tokens[0];
        pin = tokens[1];
        riseSlack = std::atof(tokens[2].c_str());
        fallSlack = std::atof(tokens[3].c_str());
        riseTransition = std::atof(tokens[4].c_str());
        fallTransition = std::atof(tokens[5].c_str());
        tokens.clear();

        return true;
    }
}

// Read timing info for the next port
// Return value indicates if the last read was successful or not.
bool Circuit::read_port_timing(string& port, double& riseSlack,
                               double& fallSlack, double& riseTransition,
                               double& fallTransition) {
    vector< string > tokens;
    bool valid = read_line_as_tokens(is, tokens);

    if(valid) {
        assert(tokens.size() == 5);
        port = tokens[0];
        riseSlack = std::atof(tokens[1].c_str());
        fallSlack = std::atof(tokens[2].c_str());
        riseTransition = std::atof(tokens[3].c_str());
        fallTransition = std::atof(tokens[4].c_str());
    }

    return valid;
}

// No need to parse the 3D LUTs, because they will be ignored
void Circuit::_skip_lut_3D() {
    std::vector< string > tokens;

    bool valid = read_line_as_tokens(is, tokens);
    assert(valid);
    assert(tokens[0] == "index_1");
    assert(tokens.size() >= 2);
    int size1 = tokens.size() - 1;

    valid = read_line_as_tokens(is, tokens);
    assert(valid);
    assert(tokens[0] == "index_2");
    assert(tokens.size() >= 2);
    int size2 = tokens.size() - 1;

    valid = read_line_as_tokens(is, tokens);
    assert(valid);
    assert(tokens[0] == "index_3");
    assert(tokens.size() >= 2);
    int size3 = tokens.size() - 1;

    valid = read_line_as_tokens(is, tokens);
    assert(valid);
    assert(tokens.size() == 1 && tokens[0] == "values");

    for(int i = 0; i < size1; ++i) {
        for(int j = 0; j < size2; ++j) {
            valid = read_line_as_tokens(is, tokens);
            assert(valid);
            assert(tokens.size() == (unsigned)size3);
        }
    }
}

ostream& operator<<(ostream& os, const LibPowerInfo& power) {
    cout << "Power related to " << power.relatedPin << " to " << power.toPin
         << ": " << endl;

    cout << "Fall power LUT: " << endl;
    cout << power.fallPower;

    cout << "Rise power LUT: " << endl;
    cout << power.risePower;

    return os;
}

ostream& operator<<(ostream& os, const LibLUT& lut) {
    if(lut.loadIndices.empty() && lut.transitionIndices.empty() &&
       lut.tableVals.empty())
        return os;

    cout << "template: " << lut.templ << endl;

    cout << "\t";
    for(unsigned i = 0; i < lut.transitionIndices.size(); ++i) {
        cout << lut.transitionIndices[i] << "\t";
    }
    cout << endl;

    for(unsigned i = 0; i < lut.loadIndices.size(); ++i) {
        cout << lut.loadIndices[i] << "\t";

        for(unsigned j = 0; j < lut.transitionIndices.size(); ++j)
            cout << lut.tableVals[i][j] << "\t";

        cout << endl;
    }

    return os;
}

ostream& operator<<(ostream& os, const LibTimingInfo& timing) {
    cout << "Timing info from " << timing.fromPin << " to " << timing.toPin
         << ": " << endl;
    cout << "Timing sense: " << timing.timingSense << endl;

    cout << "Fall delay LUT: " << endl;
    cout << timing.fallDelay;

    cout << "Rise delay LUT: " << endl;
    cout << timing.riseDelay;

    cout << "Fall transition LUT: " << endl;
    cout << timing.fallTransition;

    cout << "Rise transition LUT: " << endl;
    cout << timing.riseTransition;

    return os;
}

ostream& operator<<(ostream& os, const LibPinInfo& pin) {
    cout << "Pin " << pin.name << ":" << endl;
    // cout << "PinID: " << pin.lib_pin_id << endl ;
    cout << "capacitance: " << pin.capacitance << endl;
    cout << "maxCapacitance: " << pin.maxCapacitance << endl;
    cout << "isInput? " << (pin.isInput ? "true" : "false") << endl;
    cout << "isClock? " << (pin.isClock ? "true" : "false") << endl;
    cout << "isData? " << (pin.isData ? "true" : "false") << endl;
    cout << "End pin" << endl;

    return os;
}

ostream& operator<<(ostream& os, const LibCellInfo& cell) {
    cout << "Library cell " << cell.name << ": " << endl;

    cout << "Footprint: " << cell.footprint << endl;
    cout << "Leakage power: " << cell.leakagePower << endl;
    cout << "Area: " << cell.area << endl;
    cout << "Sequential? " << (cell.isSequential ? "yes" : "no") << endl;
    cout << "Dont-touch? " << (cell.dontTouch ? "yes" : "no") << endl;

    cout << "Cell has " << cell.pins.size() << " pins: " << endl;
    for(const auto& it : cell.pins) {
        cout << it.second << endl;
    }
    cout << "Cell has " << cell.timingArcs.size() << " timing arcs: " << endl;
    for(const auto& it : cell.timingArcs) {
        cout << it.second << endl;
    }
    cout << "Cell has " << cell.powerTables.size() << " power tables: " << endl;
    for(const auto& it : cell.powerTables) {
        cout << it.second << endl;
    }

    cout << "End of cell " << cell.name << endl << endl;

    return os;
}

ostream& operator<<(ostream& os, SOL& sol) {
    cout << "Cost: Cell " << sol.cell_name;
    cout << "/Inst " << sol.inst_name;
    cout << "/x " << sol.x;
    cout << "/width " << sol.width;
    cout << "/vt " << sol.vt;
    cout << "/delta x " << sol.delta_x;
    cout << "/best leak " << sol.cost_leak;
    cout << "/best move " << sol.cost_move;
    cout << "/best leak prev" << sol.best_leak_prev;
    cout << "/best move prev" << sol.best_move_prev << endl;
    return os;
}

void Circuit::runGR(int gr_overflow_iterations, bool fast, int slack_max_iter) {
    auto corner = _ord_timing->getCorners()[0];
    bool use_gr_correlation = false;
    int cor_step = 0;
    int numcells = g_cells.size();
#if 0
    auto block = _ord_design->getBlock();
    if(use_gr_correlation) {
        for(auto db_inst : block->getInsts()) {
            string old_type = db_inst->getMaster()->getName();
            old_master_map.push_back(old_type);
            if(!_sizer->cellName2EquaivaID.count(old_type)) {
                printf("Error in gr: not found %s\n", old_type.c_str());
            }
            string footprint = to_string(_sizer->cellName2EquaivaID[old_type]);
            auto libcell_table =
                _sizer->main_lib_cell_tables[0][check_map[footprint]];
            if(_sizer->libs[0].count(old_type) == 0) {
                printf("Error in gr: not found %s\n", old_type.c_str());
            }
            auto lib_cell = &_sizer->libs[0][old_type];
            int size_num = libcell_table->lib_vt_size_table.size();
            int old_size = lib_cell->c_size;
            int new_size = std::min(size_num - 1, old_size + cor_step);
            string new_libcell_str =
                libcell_table->lib_vt_size_table[new_size][0]->name;
            auto new_master = _ord_design->getTech()->getDB()->findMaster(
                new_libcell_str.c_str());
            if(!db_inst->isBlock() &&
               !_ord_design->isSequential(db_inst->getMaster())) {
                db_inst->swapMaster(new_master);
                printf("Swap %s to %s\n", old_type.c_str(),
                       new_libcell_str.c_str());
            }
        }
    }
#endif
    // Global connect
    auto VDDNet = _ord_design->getBlock()->findNet("VDD");
    VDDNet->setSpecial();
    VDDNet->setSigType("POWER");
    auto VSSNet = _ord_design->getBlock()->findNet("VSS");
    VSSNet->setSpecial();
    VSSNet->setSigType("GROUND");
    _ord_design->getBlock()->addGlobalConnect(nullptr, ".*", "VDD", VDDNet,
                                              true);
    _ord_design->getBlock()->addGlobalConnect(nullptr, ".*", "VSS", VSSNet,
                                              true);
    _ord_design->getBlock()->globalConnect(false, false);

    // _sta->networkChanged();
    // Legalization
    auto site = _ord_design->getBlock()
                    ->getRows()
                    .begin()
                    ->getSite();  //->getBlock()->getRows()[0].getSite()
    auto max_disp_x = int(_ord_design->micronToDBU(5) / site->getWidth());
    auto max_disp_y = int(_ord_design->micronToDBU(5) / site->getHeight());
    printf("Legalizing...\n");
    char padding_str[100];
    sprintf(padding_str, "set_placement_padding -global -left %d -right %d",
            _sizer->dp_padding, _sizer->dp_padding);
    _ord_design->evalTclString(string(padding_str));
    _sizer->legalizePlacement();
    double begin = cpuTime();
    if(_sizer->use_gr_rc) {
        // Global Route and estimate global-route RC.
        // Post-CTS DEFs can omit routing-layer geometry for top-level pins.
        // Keep the input IO-pin geometry and placement; do not synthesize
        // top-level BPin geometry with place_pins during the RC refresh.
        auto db_tech = _ord_design->getTech()->getDB()->getTech();
        auto* low_layer = db_tech->findLayer(_sizer->min_route_layer.c_str());
        auto* high_layer = db_tech->findLayer(_sizer->max_route_layer.c_str());
        if(low_layer == nullptr || high_layer == nullptr) {
            printf("Error: invalid routing layer(s): min=%s max=%s\n",
                   _sizer->min_route_layer.c_str(),
                   _sizer->max_route_layer.c_str());
            exit(1);
        }
        auto signal_low_layer = low_layer->getRoutingLevel();
        auto signal_high_layer = high_layer->getRoutingLevel();
        auto clk_low_layer = signal_low_layer;
        auto clk_high_layer = signal_high_layer;
        auto grt = _ord_design->getGlobalRouter();
        grt->clear();
        grt->setAllowCongestion(true);
        grt->setMinRoutingLayer(signal_low_layer);
        grt->setMaxRoutingLayer(signal_high_layer);
        grt->setMinLayerForClock(clk_low_layer);
        grt->setMaxLayerForClock(clk_high_layer);
        grt->setAdjustment(0.0);
        grt->setResistanceAware(false);
        grt->setVerbose(true);
        grt->setCongestionIterations(gr_overflow_iterations);
        printf("Run Global Routing...\n");
        _ord_design->evalTclString(
            "global_route -congestion_iterations " +
            to_string(gr_overflow_iterations) +
            " -allow_congestion -verbose");
        int iter = 0;
#if 0
        if(use_gr_correlation) {
            for(auto db_inst : block->getInsts()) {
                string old_type = old_master_map[iter];
                string new_libcell_str = old_type;
                auto new_master = _ord_design->getTech()->getDB()->findMaster(
                    new_libcell_str.c_str());
                if(!db_inst->isBlock() &&
                   !_ord_design->isSequential(db_inst->getMaster())) {
                    db_inst->swapMaster(new_master);
                }
                iter++;
            }
        }
#endif
        printf("Run Global Routing Time %f\n", cpuTime() - begin);
        _ord_design->evalTclString("estimate_parasitics -global_routing");
    }
    else {
        _ord_design->evalTclString("estimate_parasitics -placement");
    }
    _sta->findRequireds();
    _ord_design->evalTclString("report_tns");
    printf("Estimate Global Route RC Time %f\n", cpuTime() - begin);
}

void Circuit::init_opensta() {
    string netlistFileName = _sizer->verilogFile;
    string sdcFileName = _sizer->sdcFile;
    string spefFileName = _sizer->spefFile;
    vector< string > libs = _sizer->libLibs;
    string libPath = _sizer->libLibPath;

    string top_cell_name = _sizer->benchname;
    string clk_name = _sizer->clockName;

    // vector <LibertyLibrary*> libLibs;

    StringSet corner_names;
    corner_names.insert("0");
    string cornerName = "0";

    // Tcl Interpreter settings
#if 0
    sta_interp = Tcl_CreateInterp();
    Tcl_Init(sta_interp);
    //   // Define swig commands.
    // sta_swig_init(sta_interp);

    // define swig commands
    Sta_Init(sta_interp);
    initSta();
    sta::Sta::setSta(_sta);
    _sta->makeComponents();
    _sta->setTclInterp(sta_interp);

    // load encoded TCL functions
    evalTclInitForLibrary(sta_interp, tcl_inits);

    // initialize TCL commands
    Tcl_Eval(sta_interp, "sta::show_splash");
    Tcl_Eval(sta_interp, "sta::define_sta_cmds");
    Tcl_Eval(sta_interp, "namespace import sta::*");
    // string sta_init_str = "source -verbose [file join $env(HOME) .sta]";
    // Tcl_Eval(sta_interp, sta_init_str.c_str());
    // std::cout << Tcl_GetStringResult(sta_interp) << std::endl;
    // initialize

    cout << "STA CREATED" << endl;

    // define_corners
    _sta->makeScenes(corner_names);
    Scene* corner = _sta->findScene(cornerName);
    cout << "define_corner done" << endl;

    for(int i = 0; i < libs.size(); i++) {
        string lib_file_name = libPath + "/" + libs[i].c_str();
        cout << "LIB FILE NAME : " << lib_file_name << endl;
        LibertyLibrary* lib_tmp = _sta->readLiberty(
            lib_file_name.c_str(), corner, MinMaxAll::max(), false);
        // libLibs.push_back(lib_tmp);
    }
    cout << "read_liberty done" << endl;

    // read_netlist
    Network* network = _sta->networkReader();
    bool readVerilog = false;
    if(network) {
        _sta->readNetlistBefore();
        readVerilog = sta::readVerilogFile(netlistFileName.c_str(), _sta->networkReader());
    }
    cout << "read_verilog done : " << readVerilog << endl;

    // link_design
    bool link = _sta->linkDesign(top_cell_name.c_str());
    cout << "link_design done : " << link << endl;
    bool is_linked = network->isLinked();
    if(is_linked)
        cout << "linked: " << network->cellName(_sta->currentInstance())
             << endl;

    // read_parasitics
    bool parasitics = _sta->readSpef(
        spefFileName.c_str(), _sta->currentInstance(), MinMaxAll::max(),
        true, false, 0.0, true);
    cout << "read_parasitics done : " << parasitics << endl;

    string sdc_cmd = "read_sdc " + sdcFileName;
    std::cout << std::string(evalTclString(sdc_cmd)) << std::endl;
    std::cout << "read_sdc done !!!" << std::endl;
    // string setrc_cmd = "source " + libPath + "/../setRC.tcl";
    // std::cout << std::string(evalTclString(setrc_cmd)) << std::endl;
#else
    _ord_tech = new ord::Tech();
    const bool dual_corner = !_sizer->libMinLibs.empty();
    if(dual_corner) {
        sta::dbSta* ord_sta = _ord_tech->getSta();
        ord_sta->makeScenes({"typ", "min"});
        sta::Scene* typ_scene = ord_sta->findScene("typ");
        sta::Scene* min_scene = ord_sta->findScene("min");
        ord_sta->setCmdScene(typ_scene);
        for(const auto& lib_file : _sizer->libLibs) {
            string lib_file_name =
                libPath.empty() ? lib_file : (libPath + "/" + lib_file);
            ord_sta->readLiberty(
                lib_file_name.c_str(), typ_scene, sta::MinMaxAll::all(), true);
        }
        for(const auto& min_lib_file : _sizer->libMinLibs) {
            string lib_file_name =
                libPath.empty() ? min_lib_file : (libPath + "/" + min_lib_file);
            ord_sta->readLiberty(
                lib_file_name.c_str(), min_scene, sta::MinMaxAll::all(), true);
        }
        std::cout << "Initialized dual-corner OpenSTA scenes: typ ("
                  << _sizer->libLibs.size() << " libs) + min ("
                  << _sizer->libMinLibs.size() << " libs)\n";
    }
    else {
        for(auto lib_file : _sizer->libLibs) {
            string lib_file_name =
                libPath.empty() ? lib_file : (libPath + "/" + lib_file);
            _ord_tech->readLiberty(lib_file_name);
        }
    }
    if(_sizer->lefPath != "") {
        for(auto lef_file :
            std::filesystem::directory_iterator(_sizer->lefPath)) {
            if(std::string(lef_file.path()).find("asap7_tech") !=
               string::npos) {
                _ord_tech->readLef(lef_file.path());
            }
        }
        for(auto lef_file :
            std::filesystem::directory_iterator(_sizer->lefPath)) {
            if(std::string(lef_file.path()).find("asap7_tech") ==
               string::npos) {
                _ord_tech->readLef(lef_file.path());
            }
        }
        _ord_design = new ord::Design(_ord_tech);
    }
    else {
        for(auto lef_file : _sizer->lefFiles) {
            _ord_tech->readLef(lef_file);
        }
        _ord_design = new ord::Design(_ord_tech);
    }
    struct PristineLefLayerRC {
        std::optional<ecc::LefLayerRC> routing_rc;
        double cut_res = 0.0;
    };
    std::map<std::string, PristineLefLayerRC> pristine_lef_rc;
    if(auto* tech_pre = _ord_tech->getDB()->getTech()) {
        const double dbu_per_um = tech_pre->getDbUnitsPerMicron();
        for(auto* layer : tech_pre->getLayers()) {
            const bool routing = layer->getType() == odb::dbTechLayerType::ROUTING;
            const bool cut = layer->getType() == odb::dbTechLayerType::CUT;
            if(!routing && !cut) {
                continue;
            }
            PristineLefLayerRC entry;
            if(routing && dbu_per_um > 0.0) {
                entry.routing_rc = ecc::lefLayerRC(
                    layer->getWidth() / dbu_per_um,
                    layer->getResistance(),
                    layer->getCapacitance(),
                    layer->getEdgeCapacitance());
            }
            else if(cut) {
                if(layer->getResistance() > 0.0) {
                    entry.cut_res = layer->getResistance();
                }
                else {
                    std::optional<double> lef_via_res;
                    bool conflicting = false;
                    for(auto* via : tech_pre->getVias()) {
                        auto* bottom = via->getBottomLayer();
                        if(!via->isDefault() || !bottom ||
                           bottom->getUpperLayer() != layer ||
                           via->getTopLayer() != layer->getUpperLayer() ||
                           via->getResistance() <= 0.0) {
                            continue;
                        }
                        const double res = via->getResistance();
                        if(lef_via_res &&
                           std::abs(*lef_via_res - res) >
                               1e-9 * std::max(1.0, *lef_via_res)) {
                            conflicting = true;
                            break;
                        }
                        lef_via_res = res;
                    }
                    if(!conflicting && lef_via_res) {
                        entry.cut_res = *lef_via_res;
                    }
                }
            }
            pristine_lef_rc[layer->getName()] = entry;
        }
    }
    // _ord_design->readVerilog(_sizer->verilogFile);
    // _ord_design->link(_sizer->);
    _ord_design->readDef(_sizer->defFile, true);
    assertNoIllegalExternalPadBoundaryChain();
    const int marked_external_pad_nets
        = markExternalPadOnlyNetsDontTouch(_ord_design->getBlock());
    if(marked_external_pad_nets > 0) {
        cout << "Marked " << marked_external_pad_nets
             << " external PAD-only nets as dont-touch before timing repair."
             << endl;
    }
    // std::string spefFile = design_dir + design_name + ".spef";
    _ord_design->evalTclString("read_sdc " + _sizer->sdcFile);
    if(_sizer->setRCFile != "") {
        std::string setrc_file = _sizer->setRCFile;
        _ord_design->evalTclString("source " + setrc_file);
        printf("sdc file %s,  setRC file %s \n", _sizer->sdcFile.c_str(),
               (setrc_file).c_str());
    }
    _ord_timing = new ord::Timing(_ord_design);
    _sta = ord::OpenRoad::openRoad()->getSta();
    _ord_design->evalTclString("set_thread_count 32");
    if(_sizer->preplaceMode) {
        _ord_design->evalTclString("unset_propagated_clock [all_clocks]");
        // No -layer/-resistance/-capacitance means zero signal and clock RC.
        // repair_design also consumes wire RC without estimate_parasitics.
        _ord_design->evalTclString("set_wire_rc");
        _ord_design->evalTclString(
            "puts [format {preplace_wire_rc resistance=%g capacitance=%g estimated=%d} "
            "[est::wire_signal_resistance [sta::cmd_scene]] "
            "[est::wire_signal_capacitance [sta::cmd_scene]] "
            "[est::have_estimated_parasitics]]");
        if(!_sizer->noSPEF && _sizer->spefFile != "") {
            _ord_design->evalTclString("read_spef " + _sizer->spefFile);
            ord::OpenRoad::openRoad()->getEstimateParasitics()->initSpefParasitics();
        }
    }
    else {
        _ord_design->evalTclString(_sizer->idealClockMode
            ? "unset_propagated_clock [all_clocks]"
            : "set_propagated_clock [all_clocks]");
        if(_sizer->holdOnlyMode) {
            std::cout << "Hold-only clock mode: "
                      << (_sizer->idealClockMode ? "ideal" : "propagated")
                      << '\n';
        }
        if(dual_corner || _sizer->use_gr_rc ||
           (!_sizer->noSPEF && !_sizer->spefFile.empty())) {
            auto* tech = _ord_tech->getDB()->getTech();
            auto* estimate_parasitics =
                ord::OpenRoad::openRoad()->getEstimateParasitics();
            auto* min_layer = tech->findLayer(_sizer->min_route_layer.c_str());
            auto* max_layer = tech->findLayer(_sizer->max_route_layer.c_str());
            if(_sizer->use_gr_rc ||
               (!_sizer->noSPEF && !_sizer->spefFile.empty())) {
                if(!min_layer || !max_layer ||
                   min_layer->getRoutingLevel() == 0 ||
                   max_layer->getRoutingLevel() < min_layer->getRoutingLevel()) {
                    std::cerr << "Error: invalid GR routing-layer range: "
                              << _sizer->min_route_layer << ".."
                              << _sizer->max_route_layer << '\n';
                    exit(1);
                }
            }

            int initialized_routing_layers = 0;
            int initialized_cut_layers = 0;
            for(auto* layer : tech->getLayers()) {
                const bool routing = layer->getType() == odb::dbTechLayerType::ROUTING;
                const bool cut = layer->getType() == odb::dbTechLayerType::CUT;
                if(!routing && !cut) {
                    continue;
                }

                const auto pris_it = pristine_lef_rc.find(layer->getName());
                const std::optional<ecc::LefLayerRC> lef_rc =
                    (pris_it != pristine_lef_rc.end())
                        ? pris_it->second.routing_rc
                        : std::nullopt;
                const double lef_cut_resistance =
                    (pris_it != pristine_lef_rc.end())
                        ? pris_it->second.cut_res
                        : 0.0;

                for(auto* scene : _sta->scenes()) {
                    const bool force_lef_for_typ =
                        dual_corner && std::string(scene->name()) == "typ";
                    double resistance = 0.0;
                    double capacitance = 0.0;
                    if(!force_lef_for_typ) {
                        estimate_parasitics->layerRC(
                            layer, scene, resistance, capacitance);
                    }
                    if(routing && lef_rc) {
                        const auto filled = ecc::fillMissingLayerRC(
                            {resistance, capacitance}, *lef_rc);
                        if(force_lef_for_typ ||
                           filled.resistance_per_meter != resistance ||
                           filled.capacitance_per_meter != capacitance) {
                            estimate_parasitics->setLayerRC(
                                layer, scene, filled.resistance_per_meter,
                                filled.capacitance_per_meter);
                            ++initialized_routing_layers;
                        }
                    }
                    else if(cut && (force_lef_for_typ || resistance == 0.0)) {
                        if(lef_cut_resistance > 0.0) {
                            estimate_parasitics->setLayerRC(
                                layer, scene, lef_cut_resistance, capacitance);
                            ++initialized_cut_layers;
                        }
                    }

                    if(_sizer->use_gr_rc ||
                       (!_sizer->noSPEF && !_sizer->spefFile.empty())) {
                        if(cut) {
                            estimate_parasitics->layerRC(
                                layer, scene, resistance, capacitance);
                            if(resistance <= 0.0) {
                                std::cerr << "Warning: cut layer " << layer->getName()
                                          << " has no layer resistance in corner "
                                          << scene->name() << "; no unambiguous "
                                          << "default LEF via RC; configure "
                                          << "-setRCFile if needed\n";
                            }
                        }
                        if(routing && min_layer && max_layer &&
                           layer->getRoutingLevel() >= min_layer->getRoutingLevel() &&
                           layer->getRoutingLevel() <= max_layer->getRoutingLevel()) {
                            estimate_parasitics->layerRC(
                                layer, scene, resistance, capacitance);
                            if(!std::isfinite(resistance) ||
                               !std::isfinite(capacitance) ||
                               resistance <= 0.0 || capacitance <= 0.0) {
                                std::cerr << "Error: GR layer " << layer->getName()
                                          << " has missing RC in corner "
                                          << scene->name() << "; check tech LEF or "
                                          << "-setRCFile\n";
                                exit(1);
                            }
                            std::cout << "GR layer RC " << layer->getName()
                                      << " corner=" << scene->name()
                                      << " R=" << resistance << " ohm/m C="
                                      << capacitance << " F/m\n";
                        }
                    }
                }
            }
            std::cout << "Initialized " << initialized_routing_layers
                      << " routing and " << initialized_cut_layers
                      << " cut layer/corner RC entries from tech LEF.\n";
        }
        if(dual_corner) {
            _ord_design->evalTclString("set_wire_rc -signal -layer " +
                                       _sizer->min_route_layer + " -corner typ");
            _ord_design->evalTclString("set_wire_rc -clock -layer " +
                                       _sizer->min_route_layer + " -corner typ");
            if(_sizer->hasPlacementWireRCOverride() && !_sizer->use_gr_rc) {
                std::ostringstream wire_rc_stream;
                wire_rc_stream << std::setprecision(12)
                               << " -corner min"
                               << " -resistance "
                               << _sizer->placementWireResistance() / 1000.0
                               << " -capacitance "
                               << _sizer->placementWireCapacitance();
                const std::string wire_rc = wire_rc_stream.str();
                _ord_design->evalTclString("set_wire_rc -signal" + wire_rc);
                _ord_design->evalTclString("set_wire_rc -clock" + wire_rc);
                std::cout << "placement_wire_rc override corner=min resistance="
                          << _sizer->placementWireResistance() << " ohm/um "
                          << "capacitance=" << _sizer->placementWireCapacitance()
                          << " pF/um source=" << _sizer->placementWireRCCorner()
                          << std::endl;
            }
            else {
                _ord_design->evalTclString("set_wire_rc -signal -layer " +
                                           _sizer->min_route_layer + " -corner min");
                _ord_design->evalTclString("set_wire_rc -clock -layer " +
                                           _sizer->min_route_layer + " -corner min");
            }
            _ord_design->evalTclString(
                "foreach sc [sta::scenes] { "
                "puts [format {wire_rc corner=%s R=%g ohm/m C=%g F/m} "
                "[$sc name] [est::wire_signal_resistance $sc] "
                "[est::wire_signal_capacitance $sc]] }");
        }
        else {
            _ord_design->evalTclString("set_wire_rc -signal -layer " +
                                       _sizer->min_route_layer);
            _ord_design->evalTclString("set_wire_rc -clock -layer " +
                                       _sizer->min_route_layer);
            if(_sizer->hasPlacementWireRCOverride() && !_sizer->use_gr_rc) {
                // The ECC config stores physical CX55 values (ohm/um and pF/um).
                // This Liberty uses 1kohm resistance and 1pf capacitance UI units;
                // set_wire_rc performs the distance conversion after these values
                // are converted to the Liberty command units.
                std::ostringstream wire_rc_stream;
                wire_rc_stream << std::setprecision(12)
                               << " -resistance "
                               << _sizer->placementWireResistance() / 1000.0
                               << " -capacitance "
                               << _sizer->placementWireCapacitance();
                const std::string wire_rc = wire_rc_stream.str();
                _ord_design->evalTclString("set_wire_rc -signal" + wire_rc);
                _ord_design->evalTclString("set_wire_rc -clock" + wire_rc);
                std::cout << "placement_wire_rc override resistance="
                          << _sizer->placementWireResistance() << " ohm/um "
                          << "capacitance=" << _sizer->placementWireCapacitance()
                          << " pF/um source=" << _sizer->placementWireRCCorner()
                          << std::endl;
            }
        }
        if(!_sizer->noSPEF && _sizer->spefFile != "") {
            _ord_design->evalTclString("read_spef " + _sizer->spefFile);
            ord::OpenRoad::openRoad()->getEstimateParasitics()->initSpefParasitics();
        }
        else {
            _ord_design->evalTclString("estimate_parasitics -placement");
        }
        _ord_design->evalTclString("puts \"=== OpenSTA Initial Timing Summary ===\"");
        _ord_design->evalTclString("report_worst_slack -max -digits 3");
        _ord_design->evalTclString("report_tns -max -digits 3");
        _ord_design->evalTclString("report_worst_slack -min -digits 3");
        _ord_design->evalTclString("report_tns -min -digits 3");
        _ord_design->evalTclString(
            "puts \"max_slew_violations [sta::max_slew_violation_count] "
            "worst_slew_slack [format %.3f [sta::max_slew_check_slack]]\"");
        _ord_design->evalTclString(
            "puts \"max_cap_violations [sta::max_capacitance_violation_count] "
            "worst_cap_slack [format %.3f [sta::max_capacitance_check_slack]]\"");
    }

    // _sizer->_ckt->_ord_design->writeDef(_sizer->resultDefFile);
    // _sizer->_ckt->_ord_design->evalTclString("write_verilog " +
    //                                         _sizer->resultVerilogFile);
    // exit(0);
    int slack_max_iter = 3;
    if(numcells == 27553) {
        slack_max_iter = 3;
    }
    else if(numcells == 79919) {  // nvm , nvp
        slack_max_iter = 6;
    }
    else if(numcells == 145776) {  // ariane136
        slack_max_iter = 6;
    }
    else if(numcells == 278465) {  // aes_256
        slack_max_iter = 3;
    }
    else if(numcells == 184863) {  // hidden3
        slack_max_iter = 6;
    }
    else if(numcells == 187851) {  // mempool_tile_wrap
        slack_max_iter = 6;
    }
    else {
        slack_max_iter = 3;
    }
    if(_sizer->use_gr_rc && _sizer->spefFile == "" && !_sizer->preplaceMode) {
        runGR(_sizer->gr_rc_congestion_iterations, false, slack_max_iter);
    }

    // _sizer->incr_groute_ = new grt::IncrementalGRoute(grt, block);

    // _ord_design->evalTclString("sta::set_delay_calculator lumped_cap");
#if 0
  registerDelayCalc("unit", makeUnitDelayCalc);
  registerDelayCalc("lumped_cap", makeLumpedCapDelayCalc);
  registerDelayCalc("dmp_ceff_elmore", makeDmpCeffElmoreDelayCalc);
  registerDelayCalc("dmp_ceff_two_pole", makeDmpCeffTwoPoleDelayCalc);
  registerDelayCalc("arnoldi", makeArnoldiDelayCalc);
  registerDelayCalc("ccs_ceff", makeCcsCeffDelayCalc);
  registerDelayCalc("ccs_sim", makeCcsSimDelayCalc);
#endif
    // _ord_timing->makeEquivCells();
    // _ord_design->evalTclString("report_wns");
#endif
}

// Slowest path
void Circuit::readDesign_opensta(sta::dbSta* _sta) {
    string netlistFileName = _sizer->verilogFile;
    string sdcFileName = _sizer->sdcFile;
    string spefFileName = _sizer->spefFile;
    vector< string > libs = _sizer->libLibs;
    string top_cell_name = _sizer->benchname;
    string clk_name = _sizer->clockName;

    Network* network = _sta->networkReader();

    string strLibName;
    string strCellName;
    string strViewName;

    strLibName = _sizer->benchname;
    strCellName = _sizer->benchname;
    strViewName = "abstract";

    string libName = _sizer->benchname;
    string viewName = strViewName;
    string libPath = _sizer->benchname;

    auto* db_network = _sta->getDbNetwork();
    auto* block = _ord_design->getBlock();
    int gateNum = block->getInsts().size();

    // read in the gates
    int iter_i = 0;
    for(auto* db_inst : block->getInsts()) {
        if(iter_i % 1000 == 0) {
            printf("Read %d / %d Instances\n", iter_i, gateNum);
            fflush(stdout);
        }
        iter_i++;
        auto* master = db_inst->getMaster();
        assert(master != nullptr);
        auto* liberty_cell = db_network->libertyCell(db_inst);
        string str_cell_name = liberty_cell != nullptr ? liberty_cell->name()
                                                       : master->getName();

        // NEW CELL
        CELL tmpCell;
        tmpCell.type = str_cell_name;
        tmpCell.name = db_inst->getName();
        tmpCell.isFF = false;
        if(liberty_cell == nullptr || !master->isCore()) {
            tmpCell.isDontTouch = true;
            tmpCell.isChanged = 0;
        }

        // The VT of an instance is the VT of its library cell, which
        // assign_vt_groups() already derived; deciding it from the name here
        // would disagree with the sizing tables.
        {
            const unordered_map< string, LibCellInfo >& corner_libs =
                _sizer->libs[0];
            unordered_map< string, LibCellInfo >::const_iterator lib_iter =
                corner_libs.find(str_cell_name);
            tmpCell.c_vtype = lib_iter != corner_libs.end()
                                  ? lib_iter->second.c_vtype
                                  : default_vtype;
        }

        unsigned tmpCellId = _sizer->_ckt->g_cells.size();

        _sizer->_ckt->cell2id.insert(
            pair< string, unsigned >(tmpCell.name, tmpCellId));

        //       cout << "Name and ID: " << network->pathName(inst) << " : " <<
        //       tmpCellId << endl;

        _sizer->_ckt->g_cells.push_back(tmpCell);
    }

    // NET ITERATION
    // Slowest path
    string pattern_str = "*";
    Instance* top_inst = network->topInstance();
    NetSeq* nets = new NetSeq;
    PatternMatch pattern(pattern_str.c_str(),
                         /* is_regexp */ true,
                         /* nocase */ true,
                         /* Tcl_interp* */ nullptr);
    network->findNetsHierMatching(top_inst, &pattern, *nets);
    int netsNum = nets->size();
    iter_i = 0;
    for(auto net : _ord_design->getBlock()->getNets()) {
        if(iter_i % 1000 == 0) {
            printf("Read %d / %d Nets\n", iter_i, netsNum);
        }
        iter_i++;

        string netName = net->getName();
        if(netName.substr(0, 11) == "UNCONNECTED") {
            // con("debug debug!!");
            continue;
        }
        // if(netName == "s_sys_clk_buf") {
        //     continue;
        // }
        if(strcmp(netName.c_str(), string("SE").c_str()) == 0 ||
           strcmp(netName.c_str(), string("SI").c_str()) == 0 ||
           strcmp(netName.c_str(), string("SO").c_str()) == 0 ||
           //    strcmp(netName.c_str(), string("RESET").c_str()) == 0 ||
           //    strcmp(netName.c_str(), string("SET").c_str()) == 0 ||
           strcmp(netName.c_str(), string("HRESETn").c_str()) == 0)
            continue;
        // cout << "Net Name: " << network->pathName(net) << endl;

        if(net->getSigType() == "POWER" || net->getSigType() == "GROUND") {
            // logFile << "power / ground net " << endl;
            continue;
        }

        // if(network->netCount() == 0) {
        //     // logFile << "0 term net: " << netName <<" found : ignore."<<
        //     endl; continue;
        // }

        // NEW NET
        NET tmpNet;
        unsigned tmpNetId = _sizer->_ckt->g_nets[0].size();
        tmpNet.name = netName;

        _sizer->_ckt->net2id.insert(
            pair< string, unsigned >(netName, tmpNetId));

        // NET -- PINS
        // here are the gates connected to the net

        int net_pin_num = 0;
        for(auto instTerms_iter : net->getITerms()) {
            net_pin_num++;
            auto* db_inst = instTerms_iter->getInst();
            string instGateName = db_inst ? db_inst->getName() : "<null>";
            auto gate_iter = _sizer->_ckt->cell2id.find(instGateName);

            if(gate_iter == _sizer->_ckt->cell2id.end() ||
               gate_iter->second >= _sizer->_ckt->g_cells.size()) {
                printf("unmapped iterm: net=%s inst=%s pin=%s\n",
                       netName.c_str(), instGateName.c_str(),
                       instTerms_iter->getName().c_str());
                if(db_inst != nullptr && db_inst->getMaster() != nullptr) {
                    auto* master = db_inst->getMaster();
                    printf("unmapped master: name=%s is_block=%d\n",
                           master->getName().c_str(), master->isBlock());
                }
                fflush(stdout);
                abort();
            }

            const unsigned gateId = gate_iter->second;
            CELL& cell = _sizer->_ckt->g_cells[gateId];

            string pin_name = instTerms_iter->getName();

            string termName = instTerms_iter->getMTerm()->getName();
            // if(pin_name.find("RESET") != string::npos) {
            //     printf("Find RESET pin!!! %s\n", pin_name.c_str());
            // }
            // NEW PIN
            PIN tmpPin;
            tmpPin.id = _sizer->_ckt->g_pins.size();
            tmpPin.name = termName.c_str();
            tmpPin.net = _sizer->_ckt->g_nets[0].size();
            tmpPin.owner = gateId;

            _sizer->_ckt->pin2id.insert(
                pair< string, unsigned >(pin_name, tmpPin.id));
            _sizer->_ckt->g_pins.push_back(tmpPin);

            // auto* dir = instTerms_iter->getMTerm()->getDirection();

            if(instTerms_iter->isOutputSignal()) {
                cell.outpins.push_back(tmpPin.id);
                tmpNet.inpin = tmpPin.id;
                cell.pinchar.insert(
                    pair< string, unsigned >(tmpPin.name, tmpPin.id));
            }
            else {
                cell.inpins.push_back(tmpPin.id);
                cell.pinchar.insert(
                    pair< string, unsigned >(tmpPin.name, tmpPin.id));
                tmpNet.outpins.push_back(tmpPin.id);
            }

        }  // NET -- INST PINS

        // printf("Net %s has %d pins\n", netName.c_str(), net_pin_num);
        // PI/PO
        // InstancePinIterator
        // *top_level_pins_iter=network->pinIterator(network->topInstance());

        for(auto term : net->getBTerms()) {
            string termName = term->getName();

            // NEW PIN
            PIN tmpPin2;
            tmpPin2.id = _sizer->_ckt->g_pins.size();
            tmpPin2.name = termName;
            tmpPin2.net = tmpNetId;
            tmpPin2.owner = UINT_MAX;
            assert(pin2id.find(termName) == pin2id.end());

            if(term->getIoType() == "OUTPUT") {
                _sizer->_ckt->outdelays.insert(
                    pair< string, double >(termName, 0.0));
                _sizer->_ckt->POs.push_back(tmpPin2.id);
                tmpNet.outpins.push_back(tmpPin2.id);
                tmpPin2.isPO = true;
            }
            else {
                _sizer->_ckt->indelays.insert(
                    pair< string, double >(termName, 0.0));
                _sizer->_ckt->PIs.push_back(tmpPin2.id);
                tmpNet.inpin = tmpPin2.id;
                tmpPin2.isPI = true;
            }
            _sizer->_ckt->pin2id.insert(
                pair< string, unsigned >(termName, tmpPin2.id));
            _sizer->_ckt->g_pins.push_back(tmpPin2);

        }  // PI/PO END

        for(unsigned corner = 0; corner < _sizer->numCorners; ++corner) {
            _sizer->_ckt->g_nets[corner].push_back(tmpNet);
        }

    }  // NET ITERATION END

    // SDC Copy runing
    // TODO:
    int mode = 0;
    auto* sdc = _sta->cmdSdc();
    auto* clock = sdc->clocks().at(mode);
    _sizer->clk_name[mode] = clock->name();
    _sizer->clk_period[mode] = clock->period() / _sizer->time_unit;  // ?
    auto* clk_pin = *(clock->pins().begin());
    std::string clock_port_name = this->_sta->network()->portName(clk_pin);
    _sizer->clk_port[mode] = clock_port_name;

    float slew = 0.0;
    bool is_exist = false;
    clock->slew(sta::RiseFall::rise(), MinMax::max(), slew, is_exist);
    slew = slew / _sizer->time_unit;  //?
    _sizer->inrtran[mode].insert(
        std::pair< unsigned, double >(pin2id[clock_port_name], slew));

    clock->slew(sta::RiseFall::fall(), MinMax::max(), slew, is_exist);
    slew = slew / _sizer->time_unit;
    _sizer->inftran[mode].insert(
        std::pair< unsigned, double >(pin2id[clock_port_name], slew));
    auto input_delay_iterator = sdc->inputDelays().begin();
    // auto* input_delay_iterator = ;
    while(input_delay_iterator != sdc->inputDelays().end()) {
        auto* input_delay = *input_delay_iterator;
        string port_name = _sta->network()->portName(input_delay->pin());
        auto delays = input_delay->delays();
        // do not care min delay
        auto max_rise_delay =
            delays->value(sta::RiseFall::rise(), MinMax::max());
        auto max_fall_delay =
            delays->value(sta::RiseFall::fall(), MinMax::max());
        max_fall_delay /= _sizer->time_unit;
        max_rise_delay /= _sizer->time_unit;
        _sizer->inrdelays[mode].insert(
            pair< unsigned, double >(pin2id[port_name], max_rise_delay));
        _sizer->infdelays[mode].insert(
            pair< unsigned, double >(pin2id[port_name], max_fall_delay));
        input_delay_iterator++;
    }

    auto out_delay_iterator = sdc->outputDelays().begin();
    while(out_delay_iterator != sdc->outputDelays().end()) {
        auto* output_delay = *out_delay_iterator;
        string port_name = _sta->network()->portName(output_delay->pin());
        auto delays = output_delay->delays();

        // do not care min delay
        auto max_rise_delay =
            delays->value(sta::RiseFall::rise(), MinMax::max());
        auto max_fall_delay =
            delays->value(sta::RiseFall::fall(), MinMax::max());
        max_fall_delay /= _sizer->time_unit;
        max_rise_delay /= _sizer->time_unit;
        _sizer->outdelays[mode].insert(
            pair< string, double >(port_name, max_rise_delay));
        _sizer->outdelays[mode].insert(
            pair< string, double >(port_name, max_fall_delay));
        out_delay_iterator++;
    }

    const PortExtCapMap& port_cap_map = sdc->portExtCapMap();
    for(auto [port, cap] : port_cap_map) {
        std::string port_name =
            reinterpret_cast< const sta::ConcretePort* >(port)->name();
        double load =
            cap.pinCap()->value(sta::RiseFall::rise(), MinMax::max());
        assert(load < 1e31);
        load /= _sizer->cap_unit;  // ?FIXME:
        g_pins[pin2id[port_name]].cap = load;
    }

    for(auto [port, cap] : port_cap_map) {
        auto* drive = sdc->findInputDrive(const_cast< sta::Port* >(port));
        if(!drive) {
            continue;
        }
        std::string port_name =
            reinterpret_cast< const sta::ConcretePort* >(port)->name();
#ifdef DRIVER_CELL
        std::string driverSize;
        if(!drive->hasDriveCell(sta::RiseFall::rise(), MinMax::max())) {
            continue;
        }
        else {
            std::string driverSize =
                drive->driveCell(sta::RiseFall::rise(), MinMax::max())
                    ->cell()
                    ->name();
        }
        unsigned driverInPin = g_pins[pin2id[port_name]].lib_pin;
        unsigned driverOutPin = g_pins[pin2id[port_name]].lib_pin;
        LibCellInfo& lib_cell = _sizer->libs[mode].find(driverSize)->second;

        // JLTimingArc: add driverOutPin info
        std::map< unsigned, LibPinInfo >::iterator it;
        for(it = lib_cell.pins.begin(); it != lib_cell.pins.end(); ++it) {
            if((it->second).isInput == true) {
                driverInPin = lib_cell.lib_pin2id_map[(it->second).name];
            }
            if((it->second).isOutput == true) {
                driverOutPin = lib_cell.lib_pin2id_map[(it->second).name];
            }
        }
        _sizer->drivers[mode].insert(
            std::pair< unsigned, string >(pin2id[port_name], driverSize));
        _sizer->driverInPins[mode].insert(
            std::pair< unsigned, unsigned >(pin2id[port_name], driverInPin));
        // JLTimingArc: add driverOutPin info
        _sizer->driverOutPins[mode].insert(
            std::pair< unsigned, unsigned >(pin2id[port_name], driverOutPin));
#endif
        float slew = 0.0;
        bool is_exist = false;
        drive->slew(sta::RiseFall::rise(), sta::MinMax::max(), slew, is_exist);
        slew /= _sizer->time_unit;  //?
        _sizer->inrtran[mode].insert(
            std::pair< unsigned, double >(pin2id[port_name], slew));

        drive->slew(sta::RiseFall::fall(), sta::MinMax::max(), slew, is_exist);
        slew /= _sizer->time_unit;  //?
        _sizer->inftran[mode].insert(
            std::pair< unsigned, double >(pin2id[port_name], slew));
    }
}

void Circuit::readSpef_opensta(sta::dbSta* _sta) {
    cout << "[opensta] reading spef..." << endl;
    node2id.clear();
    Scene* _corner = _sta->scenes()[0];
    const MinMax* cnst_min_max;
    cnst_min_max = MinMaxAll::max()->asMinMax();
    Parasitics* parasitics = _corner->parasitics(cnst_min_max);

    int corner = 0;
    for(unsigned i = 0; i < g_nets[corner].size(); ++i) {
        g_nets[corner][i].subNodeVec.clear();
    }

    for(unsigned i = 0; i < g_nets[corner].size(); ++i) {
        node2id.clear();
        string netNameStr = g_nets[corner][i].name;
        assert(net2id[netNameStr] == i);
        double totcap = 0.0;
        // g_nets[corner][i].cap = totcap;
        vector< SUB_NODE >* subNodeVecPtr = &g_nets[corner][i].subNodeVec;
        string name;
        string attr;

        int node_index = 1;
        std::vector< SUB_NODE >::iterator subNodeIter;
        auto ord_net = _ord_design->getBlock()->findNet(netNameStr.c_str());
        sta::dbSta* sta = _sizer->_ckt->_ord_timing->getSta();
        sta::Net* net = sta->getDbNetwork()->dbToSta(ord_net);
        Parasitic* net_parasitic = parasitics->findParasiticNetwork(net);
#if 0
        
        auto drivers = sta->network()->drivers(net);

        if(!drivers || drivers->empty()) {
            printf("Error: net %s don't have drivers\n", netNameStr.c_str());
            continue;
        }
        PinSet::Iterator drvr_iter(drivers);
        const Pin* drvr_pin = drvr_iter.next();
        Parasitic* net_parasitic =
            parasitics->findPiElmore(drvr_pin, sta::RiseFall::rise(), ap);
#endif
        float pin_cap;
        float wire_cap;
        _sta->connectedCap(net, _corner, sta::MinMax::max(), pin_cap, wire_cap);
        // double t_cap = wire_cap / _sizer->cap_unit;
        // g_nets[corner][i].cap = t_cap;
        if(ord_net->getSigType() == "CLOCK") {
            // printf("net %s is clock\n", netNameStr.c_str());
            g_nets[corner][i].is_clock = true;
            // continue;
        }
        if(ord_net->getName() == _sizer->clk_name[0]) {
            g_nets[corner][i].is_clock = true;
            continue;
        }

        double t_cap = wire_cap / _sizer->cap_unit;
        if(t_cap >= 10000) {
            printf("net %s cap %f\n", netNameStr.c_str(), t_cap);
        }
        // if(_sizer->use_margin) {
        //     t_cap *= 1.05;
        // }
        g_nets[corner][i].cap = t_cap;
        if(net_parasitic == nullptr) {  //||
            // ord_net->getName().find("tile_id_i") != string::npos ||
            printf("net %s don't have parasitic\n", netNameStr.c_str());
            continue;
        }
        // printf("net %s has parasitic\n", netNameStr.c_str());
        assert(net_parasitic);
        NetConnectedPinIterator* connPinIter =
            _sta->network()->connectedPinIterator(net);

        SUB_NODE sn;
        sn.isSink = false;
        sn.id = 0;
        sn.pinId = -1;
        subNodeVecPtr->push_back(sn);
        ConcreteParasitic* conc_para =
            static_cast< ConcreteParasitic* >(net_parasitic);
        sta::ConcreteParasiticNetwork* conc_net_para =
            static_cast< sta::ConcreteParasiticNetwork* >(conc_para);
        for(auto pin : ord_net->getITerms()) {
            string pin_name = pin->getName();
            // if(pin_name ==
            //    "u_NV_NVDLA_cmac_u_core_u_mac_0_mul_128_55_g7067/CON") {
            //     puts("debug debug");
            // }
            if(pin_name == "RDN" || pin_name == "RDP" || pin_name == "RSTN" ||
               pin_name == "RSTP") {
                continue;
            }
            if(strcmp(pin_name.c_str(), string("SE").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("SI").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("SO").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("HRESETn").c_str()) == 0)
                continue;

            SUB_NODE sn;
            // readSpefChangePinName(pin_name);
            if(pin_name == "u_NV_NVDLA_sdp_u_rdma/u_mrdma_u_eg/g141133/Y") {
                std::cout << __LINE__ << "zero para"
                          << "u_NV_NVDLA_sdp_u_rdma/u_mrdma_u_eg/g141133/Y"
                          << std::endl;
            }
            // Input
            if(pin->isOutputSignal()) {
                assert(pin2id.count(pin_name));
                int p_id = pin2id[pin_name];
                subNodeVecPtr->at(0).pinId = p_id;
                g_pins[p_id].spef_pin = 0;
                node2id[pin_name] = 0;
            }
            else {
                // Output
                sn.isSink = true;
                sn.id = node_index++;

                node2id[pin_name] = sn.id;

                sn.pin_name = pin_name;
                subNodeVecPtr->push_back(sn);
            }
            // printf("node str %s\n", pin_name.c_str());
        }
        for(auto pin : ord_net->getBTerms()) {
            string pin_name = pin->getName();
            // if(pin_name ==
            //    "u_NV_NVDLA_cmac_u_core_u_mac_0_mul_128_55_g7067/CON") {
            //     puts("debug debug");
            // }
            if(strcmp(pin_name.c_str(), string("SE").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("SI").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("SO").c_str()) == 0 ||
               strcmp(pin_name.c_str(), string("HRESETn").c_str()) == 0)
                continue;

            SUB_NODE sn;
            // readSpefChangePinName(pin_name);
            if(pin_name == "u_NV_NVDLA_sdp_u_rdma/u_mrdma_u_eg/g141133/Y") {
                std::cout << __LINE__ << "zero para"
                          << "u_NV_NVDLA_sdp_u_rdma/u_mrdma_u_eg/g141133/Y"
                          << std::endl;
            }
            // Input
            if(pin->getIoType() == "INPUT") {
                assert(pin2id.count(pin_name));
                int p_id = pin2id[pin_name];
                subNodeVecPtr->at(0).pinId = p_id;
                g_pins[p_id].spef_pin = 0;
                node2id[pin_name] = 0;
            }
            else {
                // Output
                sn.isSink = true;
                sn.id = node_index++;

                node2id[pin_name] = sn.id;
                sn.pin_name = pin_name;

                // sn.pinId = pin2id[pin_name];
                // g_pins[sn.pinId].spef_pin = sn.id;

                subNodeVecPtr->push_back(sn);
            }
            // printf("node str %s\n", pin_name.c_str());
        }
        // CAP (both pin nodes and internal sub-nodes)
        for(sta::ParasiticNode* para_node : conc_net_para->nodes()) {
            ConcreteParasiticNode* node =
                static_cast< ConcreteParasiticNode* >(para_node);

            string fromNodeNameStr = node->name(_sta->network());
            readSpefChangePinName(fromNodeNameStr);
            std::map< string, int >::const_iterator node2IdIter1 =
                node2id.find(fromNodeNameStr);
            float value_cap =
                node->capacitance() / _sizer->cap_unit;
            if(node2IdIter1 != node2id.end()) {
                subNodeVecPtr->at(node2IdIter1->second).cap = value_cap;
            }
            else {
                SUB_NODE sn;
                sn.cap = value_cap;
                sn.id = node_index++;
                node2id[fromNodeNameStr] = sn.id;
                subNodeVecPtr->push_back(sn);
            }
        }

        for(auto* pDev : conc_net_para->resistors()) {
            ConcreteParasiticResistor* paraDev =
                static_cast< ConcreteParasiticResistor* >(pDev);
            sta::ParasiticNode* para_node = paraDev->node1();
            sta::ParasiticNode* other_node = paraDev->node2();
            if(para_node == other_node) {
                continue;
            }
            string fromNodeNameStr = parasitics->name(para_node);
            string toNodeNameStr = parasitics->name(other_node);
            readSpefChangePinName(fromNodeNameStr);
            readSpefChangePinName(toNodeNameStr);
            std::map< string, int >::const_iterator node2IdIter1 =
                node2id.find(fromNodeNameStr);
            std::map< string, int >::const_iterator node2IdIter2 =
                node2id.find(toNodeNameStr);
            unsigned index1, index2;

            float value = parasitics->value(paraDev) / _sizer->res_unit;

            if(node2IdIter1 == node2id.end()) {
                SUB_NODE sn;
                sn.cap = 0.0;
                sn.id = node_index++;
                node2id[fromNodeNameStr] = sn.id;
                subNodeVecPtr->push_back(sn);
                index1 = sn.id;
            }
            else {
                index1 = node2IdIter1->second;
            }
            node2IdIter2 = node2id.find(toNodeNameStr);
            if(node2IdIter2 == node2id.end()) {
                SUB_NODE sn;
                sn.cap = 0.0;
                sn.id = node_index++;
                node2id[toNodeNameStr] = sn.id;
                subNodeVecPtr->push_back(sn);
                index2 = sn.id;
            }
            else {
                index2 = node2IdIter2->second;
            }

            if(index1 < subNodeVecPtr->size() &&
               index2 < subNodeVecPtr->size()) {
                subNodeVecPtr->at(index1).adj.push_back(index2);
                subNodeVecPtr->at(index2).adj.push_back(index1);
                subNodeVecPtr->at(index1).res.push_back(value);
                subNodeVecPtr->at(index2).res.push_back(value);
            }
        }
        // double t_cap = conc_net_para->capacitance() / _sizer->cap_unit;
        // g_nets[corner][i].cap = t_cap;  // FIXME:
    }
}

void Circuit::readSpefChangePinName(string& pin_name) {
    size_t index = pin_name.find(":");
    if(index != string::npos) {
        pin_name.replace(index, 1, "/");
    }
}

void evalTclInitForLibrary(Tcl_Interp* interp, const char* inits[]) {
    size_t length = 0;
    for(const char** e = inits; *e; e++) {
        const char* init = *e;
        length += strlen(init);
    }
    char* unencoded = new char[length / 3 + 1];
    int line = 0;
    char* u = unencoded;
    for(const char** e = inits; *e; e++) {
        // printf("%d\n", line);
        const char* init = *e;
        size_t init_length = strlen(init);
        for(const char* s = init; s < &init[init_length]; s += 3) {
            char code[4] = {s[0], s[1], s[2], '\0'};
            char ch = atoi(code);
            *u++ = ch;
        }
        line++;
    }
    *u = '\0';
    if(Tcl_Eval(interp, unencoded) != TCL_OK) {
        printf("%s\n", unencoded);
        printf("TCL init script: %s.\n", Tcl_GetStringResult(interp));
    };
    delete[] unencoded;
}
