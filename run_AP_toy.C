class StMaker;
class StChain;
class StAPToyMaker;

void run_AP_toy(Int_t nEvents = 100000, 
                const char* inFile = "ana.root", 
                const char* outFile = "lambda_AP_real_data_plot_neg_field_test.root") 
{
    // 1. Load mandatory STAR base libraries
    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gSystem->Load("St_base");
    gSystem->Load("StChain");
    gSystem->Load("StEvent");
    gSystem->Load("StUtilities");

    // 2. Load Database Table libraries (Required by StEmcUtil)
    gSystem->Load("libStDb_Tables.so"); // <--- FIX: Resolves _ZTV16St_emcTriggerPed
    gSystem->Load("libgeometry_Tables.so");

    // 3. Load MuDst dependencies 
    gSystem->Load("StEmcUtil"); 
    gSystem->Load("StStrangeMuDstMaker");
    gSystem->Load("StMuDSTMaker");

    // 4. Load PicoDst and Your Maker
    gSystem->Load("StPicoEvent");
    gSystem->Load("StPicoDstMaker");
    
    // Adjust path if your build directory is different
    gSystem->Load(".sl79_gcc485/LIB/StAPToyMaker.so");

    gMessMgr->SwitchOff("QA");
    // 5. Setup the STAR Analysis Chain
    StChain* chain = new StChain("StChain");

    // 6. Instantiate the Toy Maker and attach it to the chain (required for Init/Make/Finish)
    StAPToyMaker* toyMaker = new StAPToyMaker("APToyMaker", inFile, outFile);
    toyMaker->SetTotalEvents(nEvents);
    chain->Add(toyMaker);

    // 7. Initialize the Chain
    std::cout << "--- Initializing Chain ---" << std::endl;
    if (chain->Init() != 0) { 
        std::cerr << "Chain initialization failed!" << std::endl;
        return;
    }

    // 8. Execute Event Loop
    std::cout << "--- Starting Event Loop for " << nEvents << " events ---" << std::endl;
    chain->EventLoop(nEvents);

    // 9. Cleanup and Finish
    std::cout << "--- Finishing Chain ---" << std::endl;
    chain->Finish();
    
    delete chain;
    std::cout << "--- Macro Execution Complete ---" << std::endl;
    std::cout << "Output saved to: " << outFile << std::endl;
}