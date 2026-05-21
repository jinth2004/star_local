class StMaker;
class StLambdaMaker;

void run()
{

    gSystem->Load("libStarClassLibrary.so");
    gSystem->Load("libStarRoot.so");
    gSystem->Load("St_base");
    gSystem->Load("StChain");
    gSystem->Load("StEvent");
    gSystem->Load("libStDb_Tables.so");
    gSystem->Load("libgeometry_Tables.so");
    gSystem->Load("StEmcUtil");

    gSystem->Load("StStrangeMuDstMaker");
    gSystem->Load("StMuDSTMaker");

    // gSystem->Load( "StMaker" );
    gSystem->Load(".sl79_gcc485/LIB/StPicoEvent.so");
    gSystem->Load(".sl79_gcc485/LIB/StLambdaMaker.so");

    StLambdaMaker *mk = new StLambdaMaker();
    // StUPCEvent * p = 0;

    mk->Make();
}
