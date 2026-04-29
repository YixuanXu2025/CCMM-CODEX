#include <fideslib.hpp>

#include <iostream>
#include <vector>

using namespace fideslib;

int main() {
    CCParams<CryptoContextCKKSRNS> params;
    params.SetMultiplicativeDepth(1);
    params.SetScalingModSize(50);
    params.SetBatchSize(8);
    params.SetDevices({0});
    params.SetPlaintextAutoload(false);
    params.SetCiphertextAutoload(true);

    CryptoContext<DCRTPoly> cc = GenCryptoContext(params);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);

    auto keys = cc->KeyGen();
    cc->EvalMultKeyGen(keys.secretKey);
    cc->LoadContext(keys.publicKey);

    std::vector<double> x = {0.25, 0.5, 0.75, 1.0, 2.0, 3.0, 4.0, 5.0};
    std::vector<double> y = {5.0, 4.0, 3.0, 2.0, 1.0, 0.75, 0.5, 0.25};

    Plaintext px = cc->MakeCKKSPackedPlaintext(x);
    Plaintext py = cc->MakeCKKSPackedPlaintext(y);
    auto cx = cc->Encrypt(keys.publicKey, px);
    auto cy = cc->Encrypt(keys.publicKey, py);
    auto sum = cc->EvalAdd(cx, cy);

    Plaintext result;
    cc->Decrypt(keys.secretKey, sum, &result);
    result->SetLength(x.size());

    std::cout << "FIDESlib smoke test passed. Ring dimension: "
              << cc->GetRingDimension() << "\n";
    std::cout << "x + y = " << result;
    std::cout << "precision bits = " << result->GetLogPrecision() << "\n";
    return 0;
}
