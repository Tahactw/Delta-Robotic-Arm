"""Static parity contract (#2952): scripts/vision.py plain-assignment
count/target roots vs CONTROL.md vision plain-assignment anchors.

Pins the exact AST Assign count, target roots, value roots, target-count
roots and per-assignment roots (position, target types, value type,
target count, sha256 of the AST dump) in vision.py, and the documented
``vision plain-assignment`` anchor occurrences in CONTROL.md (exact set as
it stands), so the code/doc state is pinned exactly. Stdlib only; parsed
as AST/text, the target script is never imported or executed.
"""
import ast
import hashlib
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "vision.py"
DOC = ROOT / "CONTROL.md"

EXPECTED_PLAIN_ASSIGNMENT_COUNT = 146
EXPECTED_TARGET_ROOTS = {'Attribute': 17, 'Name': 105, 'Subscript': 8, 'Tuple': 19}
EXPECTED_VALUE_ROOTS = {'BinOp': 29, 'BoolOp': 1, 'Call': 47, 'Compare': 2, 'Constant': 16, 'Dict': 4, 'DictComp': 1, 'IfExp': 5, 'List': 14, 'ListComp': 4, 'Name': 10, 'Subscript': 5, 'Tuple': 8}
EXPECTED_TARGET_COUNT_ROOTS = {'1': 145, '4': 1}
EXPECTED_PLAIN_ASSIGNMENT_ROOTS = [(51, 0, ('Name',), 'Call', 1, '3e4864da44f2b79c09d6455945f964ad04e5c544bee6ab7719755cb71fce3e1a'), (52, 0, ('Tuple',), 'Tuple', 1, '24bb1fd0a9c7f5cfb127bca1e9b7a1c4d0494d4d00302e5d9401a4d968a5dd48'), (53, 0, ('Name',), 'BinOp', 1, 'bf83426bd73f80dcff085a70e550cd1392be7e3daf0fe156d15396be8602b580'), (54, 0, ('Name',), 'Name', 1, 'fad7a81242852748259ab6e40ad93e7f2104d0719e09951074b1aa4d1eb7f7f2'), (55, 0, ('Name',), 'Constant', 1, '83c6320a79bb5ce8dd2a03aa43a447b45c106cc2d22620a22dfe2c154dfbba9f'), (56, 0, ('Name',), 'Constant', 1, 'b6defe0c53e080f72c02827528aef606e3e3569e6754f1572a693b70c0bbabc7'), (61, 0, ('Name',), 'BinOp', 1, '5fadddb74cc6867f4e2bdefd0e8e1a9ccc668096c40ec0e23313d6c96d4e5000'), (68, 0, ('Name',), 'Dict', 1, '87137dcb74bb31be00b772fbde9cb91a64a6702a0da7f6e9075ecfd71d04f78f'), (77, 0, ('Name',), 'Constant', 1, 'dd11ebdb491e1db2759dfbf4bddfb962b79f2037700b8f5853004b9e2f10716b'), (78, 0, ('Name',), 'Constant', 1, 'ab50c1eaf20b2f6946dbfe5488655dc7a47405435c73dd4ac304286e10901008'), (81, 0, ('Name',), 'Constant', 1, '1eafb3fdef52a2e175eb4fabafb676ef0bf0017972c370a74740f0cd781a09bd'), (82, 0, ('Name',), 'Constant', 1, '293a0f3846e2f8f1d2ff009ea7f94caac271aad0b566fe5d5fcb8a0280ab3e38'), (83, 0, ('Name',), 'Constant', 1, '9a068a7fedb44a23a327b13f771574ee2f23cd599aa6e15cc51aacea750346a1'), (94, 0, ('Name',), 'Constant', 1, '405ee5d4623fae8d64d3354d127a2dc128c4ed243df5d6ead6cd0d806f9d8b90'), (101, 4, ('Name',), 'BinOp', 1, 'f232b2dfc559214fdbe2cb32fc64ea4ffa8052ace8cbb995249b1eeab34455cd'), (102, 4, ('Name',), 'Call', 1, 'e92557135cda97f0b3043540b6efbe01c4754d9fa373cdc349cb7d6e8d5b13d3'), (103, 4, ('Name',), 'BinOp', 1, 'ff70c3eb3bfb49dbcf82edc6c92911556d0980bbbfed48e5a5a5a61c5e94d6b6'), (112, 4, ('Name',), 'BinOp', 1, 'fa40880e8cd69946f77ea2c3c1028fb55282133a24764e1831b91c0e3693aa92'), (113, 4, ('Name',), 'BinOp', 1, 'e3e868441b2b8b5302c8aa49b95f457e26924ca66db4b5b046e42a24998ffa92'), (114, 4, ('Name',), 'Call', 1, '411537f0ed03e0f8857724239f2bd2689a7661b93c5cb7add2a1de69aed7daba'), (115, 4, ('Name',), 'BinOp', 1, '6b86adf5950d2250d902ea3f154916f3911305a643fcaee82c28359dfa5b41bd'), (116, 4, ('Name',), 'BinOp', 1, 'fe5bf8063e8226a93d6ada3946a82cd7cd6a0b59b42aaa36dee48c502cbcb6c8'), (117, 4, ('Name',), 'BinOp', 1, 'bd74d654212f7baec830f1ebb76f8e0897a67105d7c8c1f75465f68ded408289'), (124, 4, ('Name',), 'BinOp', 1, '8787e6577008b1af3fbb334a05f5610c16609cf9bde96211c5a00886e87ccd6f'), (125, 4, ('Name',), 'BinOp', 1, 'edc2aa97fdcb5bb9726905fd2ca27467a8acef47f7dc97b2155409a68d56d817'), (126, 4, ('Name',), 'BinOp', 1, 'a1ccd6917f29e784c7940916acde0296f6c146daba612a55c4797dbaa55f3f69'), (136, 4, ('Name',), 'BinOp', 1, 'c07246a4362f8dfc23990956d90d361990af6ce4ba3511de878e9d63ceb8e86d'), (137, 4, ('Name',), 'Call', 1, 'c479a9eac12263da2130cb1c68c1a04f056a397714d32a0649ec97df2a1c6703'), (138, 4, ('Name',), 'BinOp', 1, '560d151dd0618091054d9fc21de36ba51c7c94bb0a03f47ceeba682ab9b968d8'), (139, 4, ('Name',), 'Call', 1, '75f4e4c100b70e2c7a44a7fab7b0eb8e76f29e7378d9fe44628b6b0b44e84a8d'), (153, 4, ('Name',), 'DictComp', 1, 'c2a93dd803a415a940683e55b78bcbbf2526a4a437e0439a97ea797dfb28c72d'), (157, 8, ('Name',), 'Call', 1, '735a802ac2e5a4198302c00fa73160b2994cb73c174b95b28072a474f6ddd83f'), (158, 8, ('Tuple',), 'Call', 1, '56ca47c9499b290bb47f4add8343e325cde9c9e31231b63ca1456359a51f7dc5'), (159, 8, ('Name',), 'Call', 1, 'ed8d60ea78b866b036db21a181f3ba7f90ac2dc86e82d61a2d21449bd1f82ea0'), (160, 8, ('Name',), 'Call', 1, 'e3aa0f42abab3d01fb403cefecf1134e55af00cc6fa200810f4326a4395e4005'), (161, 8, ('Name',), 'Call', 1, 'b922b7d864f374eed40bf38b11776b6e682c6a1f5f9d9e62c04f8537e9d45373'), (162, 8, ('Tuple',), 'Tuple', 1, '5bd42d01b569870d4b9ae9a0f76016ebb15e9e80a0afc5a302921ef5c50471af'), (164, 12, ('Subscript',), 'List', 1, 'b0202c2a8a84ab1740d5f8198a396e83f423f2d8965e7956d20958bbe99ea114'), (167, 12, ('Subscript',), 'List', 1, '6dcc0464b5bff05127dc8cc41591cb659e43904951ad0827db27b13be7043cf5'), (170, 12, ('Subscript',), 'List', 1, '52cb10f3b65150b0d6b0a3d83863f7e4f26f0b898f61d550e2fd02ca16cf6427'), (177, 4, ('Name',), 'Call', 1, '5f456b6c331ce11d244c1ac5ab0f540e3beadefbaa0802a47317408fffd337b2'), (178, 4, ('Name',), 'List', 1, '28a8c510b2a3f54a0004c2f69a1592c8b365478e5ba32373961149631a7b0b9a'), (180, 8, ('Name',), 'Call', 1, 'd10f130142f6cfa664927a9dea272e6f7193bd647e4fd0c2d47850909a6fe5f4'), (181, 8, ('Name',), 'Call', 1, 'c98bfff72f1e4021b539ea6cd7bf8eb02cf6e961648b07802f95cc3418dd0959'), (205, 4, ('Name',), 'BinOp', 1, 'edbcefbae969effc86e2db2ae8a9dda2f60d358838cca1fafe4d8bc5e8a5d489'), (207, 4, ('Name',), 'BinOp', 1, '99621c00434792679873fb89f04932fae53db07cbb63fc9a123b12635f54083f'), (210, 8, ('Tuple',), 'Subscript', 1, '11ba3a939b6f367e60c6d6c1aa38c278e1f56976a1fbb6ceef3d1f699a6e7d0f'), (211, 8, ('Tuple',), 'Subscript', 1, '747d49266ec974ee4b5fc6d4555eddac49b45d293624d7cda4cb67a6dffb6d6f'), (212, 8, ('Name',), 'BinOp', 1, '751941e237db86ec88d350e04ffba9593ede34ce59f6e97294e6807b3058eeb0'), (214, 4, ('Name',), 'Call', 1, 'a4a42784aef172a98fe0190fc436c17d05946a87c9eaf5331d46d7964d0bb348'), (216, 4, ('Name',), 'Call', 1, '2799e5a596f97a613044456356f05c47aaad1e0cd84564aa71ae9d3be9191899'), (220, 8, ('Name',), 'Call', 1, '6973bf97ab5b72b86817cbae69658bf34d9ba1e0d7e1d3361ee20373ebdc6aa5'), (223, 8, ('Name',), 'Call', 1, '36f6d08b2e578fc1b4ec7d0448d6f9b74fc09106aa84b41c9b09e0692c5b164a'), (224, 8, ('Name',), 'Call', 1, '78812cf8ec56e542834bcb554a38d5fe281651e7408414702fd2f3e569051594'), (225, 8, ('Name',), 'Call', 1, '2c88d69edf851b1d585c526c16c4ae19662a5cd3c789bf9b5c728516752d06dc'), (235, 4, ('Tuple',), 'Call', 1, '5782e6bf7979de16c96dee381898c49bb3e7383c0cbedab255cc8b776cc8dd11'), (236, 4, ('Tuple',), 'Tuple', 1, '9bdc4b383b72c6d0bbc39bbabd9bcd425f324f7a8d37cd677cb31b24d202386b'), (237, 4, ('Name',), 'IfExp', 1, 'b356403729c4a4c8cc281cc5e4806395ed1a382df6a693524a8c533f2b1bec6a'), (238, 4, ('Name',), 'IfExp', 1, '2785124196de3f895864c44035d628884665d9d63e063a3d7574b0fde9787661'), (239, 4, ('Name',), 'Call', 1, '717ba7ee0c369fc5ba89beba21032ff1f1f430f52138f2e279d68edaf464fbc0'), (240, 4, ('Name',), 'IfExp', 1, '4ace90fa6b07766ec2ff1ed030b1879e8813c4d43f3ffed6276e9eb2d24dfde7'), (241, 4, ('Name',), 'BinOp', 1, 'ce1997b864ff437643c0a79c821c53178992df25670edde0cc15eef4f144ed07'), (255, 4, ('Name',), 'Call', 1, '5f456b6c331ce11d244c1ac5ab0f540e3beadefbaa0802a47317408fffd337b2'), (256, 4, ('Tuple',), 'Subscript', 1, '655c846c4b0e83108059ef5b2864190e625eb7afc2530c5e7d340fde07007475'), (257, 4, ('Name',), 'List', 1, '28a8c510b2a3f54a0004c2f69a1592c8b365478e5ba32373961149631a7b0b9a'), (265, 8, ('Name',), 'Constant', 1, '39656f4ba51278c5e91a271bc44998ca327407e9c8d475fe4fe50ff034408bf7'), (266, 8, ('Name',), 'Constant', 1, '2e0cfa5d8ea73d6561bb82b0a569e80091a82ade0852c6c7ce3be7a4d5d94fe4'), (268, 12, ('Name',), 'Constant', 1, 'e19d0a2d03656ff4ef3d85dd9bcbc27e794e67ba1a9d14344ad22ffdf35b63e9'), (270, 16, ('Name',), 'Tuple', 1, '00e9574528a60123c1307de9db23cf33fa8b04a1a7719db9f9bc4185af3e403f'), (271, 16, ('Name',), 'Call', 1, 'd454b8a38de6e366756f1c5daba86e5b3b16a912b6e66e8b9ce6d0804a92664d'), (272, 16, ('Name',), 'IfExp', 1, 'bc6637cf722bf643dddfd4190cee7437141a4ffec79cf363da027c5955105553'), (273, 12, ('Name',), 'BinOp', 1, '042130af58b844f217a077bf4fb988e7e21d8510fb43f30f90c41a4d729ea649'), (277, 12, ('Name',), 'Constant', 1, 'faad5477f70b8a364f3c4774be98030990f5d1047015f9eb878834655a7ca260'), (278, 8, ('Name',), 'Call', 1, '51cc1a67ccfe6e41abf0a53ec2295ef929247b9633728b27cba52b5b594a88fb'), (279, 8, ('Tuple',), 'Call', 1, 'fb4cf66f77a2b8a981064848237243c69cb8319dc0526e461c4752b74df4e145'), (282, 12, ('Name',), 'Call', 1, 'df55e94e4f6c33c95e683dadc05fd0546e1bdd80f7a8a7f7e1f148000f774ad7'), (285, 12, ('Tuple',), 'Call', 1, '3a5377e680cf1a1f889cd7b696314ac7864f3bc34a06538bca65b7da08403f2b'), (286, 12, ('Name',), 'BoolOp', 1, 'cd46b999658acab30c97e504455d4acbb95a5123a71651424f03f625debb6cc4'), (288, 12, ('Name',), 'Call', 1, '791e6f60c41e54e4fde32e028b99576c3f20400bf2de14320d494757ac66a8a2'), (289, 12, ('Name',), 'Call', 1, '9f0e8036ab0b9a050e9261f9d1e6404d383a4823002e133bb8b4f61ec29a8977'), (292, 12, ('Name',), 'BinOp', 1, '26ee1066024db479924c8a17edd4d4f62c4ff82c8f94cd7ddd0c779a2e3ba4c9'), (293, 12, ('Name',), 'BinOp', 1, 'e98d1303c27b3cfe0f9d643cd58ec2c898dfc4c8efd964981170a1fbe5d7b422'), (294, 12, ('Tuple',), 'Call', 1, '48ee9d2d2ad39208c183d037ecba04ac10cf814dd976eea6ea3572bcd49c7097'), (297, 12, ('Name',), 'Compare', 1, '3f940de88d7ed01b63afd8ed7f34ffd94f8493e24d44aac6fe0e307f982fe230'), (309, 12, ('Name',), 'BinOp', 1, 'a13d535c00774f8b7bc3e7c8b1590f60dd6c5be16723271c90e530b965485c79'), (325, 4, ('Name',), 'Call', 1, 'd74a86f6896f1ef7e7a510101853175cf62a10e31246e24b4d99441ebc9ac033'), (326, 4, ('Name',), 'Call', 1, 'ac32a6163ca1a6d86fe0b1a6040d80bcad537c2239ddae0a82234971498a8f57'), (348, 8, ('Attribute',), 'List', 1, 'a0429d37c6484c79e897f989e4748e6bfc775604f7fd1997778b02b382ec87c5'), (349, 8, ('Attribute',), 'Constant', 1, '1e4ab0539eb3a1bc9f2f58350394640a7f6c3463d7be61a4455df918ef007a5d'), (350, 8, ('Attribute',), 'Name', 1, 'b84fd7a452a5bfacdfff4d2ecb6f358ed45a5ef0d943d93896e7c6526477f12e'), (351, 8, ('Attribute',), 'Name', 1, '4e236578fd37bc9f925f61c0e99835103cb88c4e993c010eb6327e10e82e1e49'), (352, 8, ('Attribute',), 'Name', 1, 'bddbcadc693dee4cfcfb82ce9d95eae2d9b6caf134b1e63177707fa31c566379'), (353, 8, ('Attribute',), 'Name', 1, 'a43c2af26c4af76d182ce97cdf2a0724b8569a3e740553979d417cef5d74e7e2'), (354, 8, ('Attribute',), 'Name', 1, '6110f22512fe82eced5aaf19c8fd1112f2584de25bdb100280adb32dea2524bd'), (355, 8, ('Attribute',), 'Dict', 1, 'c26b41c4b8af1f730f5e02ddd284cc9f4edf0e0669275e502a18da6973bc8177'), (362, 8, ('Name',), 'Call', 1, '21fcbd36b37109f9e1b6d62d040c38378511cedcb6a9aa8814ab68078770f3a7'), (366, 8, ('Name',), 'List', 1, '416dff638023c8495707acc98827473b57bcb7f7fe8ea17adee48ee4ac87ac2e'), (375, 8, ('Attribute',), 'Name', 1, '2ea34764006fc3968f80b080e24b8930b63afd9be98c75ac34e34c0170b8dad8'), (378, 8, ('Name',), 'Subscript', 1, '7f5d19cd6a40a80cda758e031aee4535764862f836979f662626f6d02302eb1e'), (381, 8, ('Name',), 'BinOp', 1, 'c837b6b6aa01d02d6313649318f34d59f844ab6396577da53309fb6eb268cff8'), (382, 8, ('Name',), 'Call', 1, '5788a72672e6d857797829bbf628c84feaf92591b2b615a23b4d9e429276d0f8'), (385, 8, ('Name',), 'BinOp', 1, '80e1b48cff362e11ad9388d99ff9a8678536c1d4bed63ee0b3810cf1531b3a63'), (386, 8, ('Name',), 'BinOp', 1, '0c90585855e9911d5bd83e464f99255ba281e73ce10ed9dc6d24a2442e5f7456'), (387, 8, ('Name',), 'Call', 1, '8071da4047c1b6e6bb67436cbf8f474502e5b9de6d6fa46edf73cd25c40149da'), (391, 8, ('Tuple',), 'Tuple', 1, '5baa277e4a7df60ce7f6ffc4965086640555e586f66bb90bc091d3e4be18a295'), (395, 8, ('Name',), 'ListComp', 1, '33c6d936b2f464627886cc29ef34c15e63161598409a8c91bdc0ce0cb512f8ed'), (401, 8, ('Name',), 'List', 1, '59f64a2b3b409482eecc47c8beeb95e109ac0d6a0c9d59ae73b6c6554358d375'), (403, 12, ('Tuple',), 'Call', 1, '5e7e119160ec2d9a40ce041a9757d38e1d98799f76a5c94cdce5da516c7e841e'), (404, 12, ('Name',), 'Call', 1, '7374559a58714185671689911820a34fca30bbb6df444cfcc0a028f9593d3e9d'), (408, 16, ('Name',), 'Call', 1, '0e992e22100f400b2e65468ec3d199100bf79bb42a5ac524899900bafb5bfad2'), (412, 8, ('Tuple',), 'Tuple', 1, '11043bc1fb31b09ee8531678a9dde78e1801f4a86c767bb193fde7b058a77d00'), (416, 12, ('Subscript',), 'Name', 1, 'e19ac4aa9a32b61bbb10625fcde0a42df47eb17325aa411d375d149e7c7c34ce'), (421, 16, ('Name',), 'Subscript', 1, '4bb9de4b724b680e7ba987e0e1053dc3f4bf5249755823a7ce205dad4f7cdfe6'), (423, 16, ('Subscript',), 'ListComp', 1, 'd22e10b14f2a3583095c38aab7acd6c9cd5457c7b09ec9ab6eefbfd5060d7a8b'), (426, 16, ('Name',), 'Compare', 1, 'fbf401fee16b600d48e9ca02f2b5c21b60af0ef64fea03d0a5e65624821cd84e'), (434, 16, ('Subscript',), 'BinOp', 1, 'e9e89ef75e01cc163dd0e5942a649088e8408d9cc6a4c9a4a34277035d3e2819'), (451, 8, ('Name',), 'BinOp', 1, 'e0fa0db4a115d597e0feb22885e0f2faf7875fb373d689bb8c95b803f1d25bb0'), (477, 4, ('Tuple',), 'Name', 1, 'b0736198cb13b95cd01a7aeb7d1f326f63f418f691f14d7fc5abd2fc99fe188b'), (478, 4, ('Name',), 'List', 1, '7b9837ff94c982acc80a48c0cff661843168fa2ea5c7c8d5b9ea653cbcbff821'), (482, 8, ('Tuple',), 'Call', 1, 'ad46fa3088329bb6fbb15fe0b71423e063a973b264b730588f0347f7a792733d'), (486, 8, ('Tuple',), 'Call', 1, '838e7edda336fd52a17830c0ac133e396a3f583ff60ff33b56c755a09882a308'), (487, 8, ('Name',), 'IfExp', 1, 'd2cef00f624bcdab4b580ce79539b8b4873f70d34743b7a2d7ade1ae56d7f849'), (491, 4, ('Name',), 'ListComp', 1, '56bfd0d3ad9a0f2505badcc0d217a2bea21af120ef712429d945ecee1890cd42'), (493, 8, ('Name',), 'Call', 1, 'da608f2388314edbc437a7aa7e479da441b8249504055f9999235c8734c5256e'), (511, 4, ('Name',), 'ListComp', 1, '33c6d936b2f464627886cc29ef34c15e63161598409a8c91bdc0ce0cb512f8ed'), (512, 4, ('Name',), 'List', 1, '59f64a2b3b409482eecc47c8beeb95e109ac0d6a0c9d59ae73b6c6554358d375'), (517, 12, ('Name',), 'Call', 1, '69ac292f487c3156bb4a8063acf9d8a049dbdf3befce806f66abfbd6b6d10a31'), (521, 4, ('Tuple',), 'Tuple', 1, 'b94bb8954aed17848eae80ac63e636ae7cb020f50366d8845d332d8a4527a10b'), (528, 4, ('Name',), 'Call', 1, '0af9a92aa00d229eef3c1311f68b72e2b23c1a9c0c0f98d8bfecee557f9457c3'), (529, 4, ('Name',), 'BinOp', 1, 'd645cd69116f041d14c901737ac32071e0d57a0a9ed8ba03cda5ad6fd5644304'), (530, 4, ('Name',), 'BinOp', 1, 'f8b4f56a4744a5c26f5f2b9611b68a46305b8cd62b97f18c5f7196c2770e0d33'), (551, 4, ('Name',), 'Dict', 1, '2355388a02a44d240d2722442956cb4785d1f947408fa89753c1e684035c21cb'), (552, 4, ('Name',), 'Constant', 1, 'ca63157302d22131877986ee79add6fb21eec596993bb0cad62f07e11933091f'), (554, 8, ('Name',), 'List', 1, '59f64a2b3b409482eecc47c8beeb95e109ac0d6a0c9d59ae73b6c6554358d375'), (559, 16, ('Name',), 'Call', 1, 'c4009b30c6fdb119374a16e0f5138877b78e6665ec0a815c0b259c5876576c89'), (563, 8, ('Tuple',), 'Tuple', 1, '155d048aa83f31aa8c223af312b7acea0370bddc318bfa8b0e18cc7e1084eda0'), (571, 12, ('Subscript',), 'Name', 1, 'd9080e38cc1648e95f6b861cb60759699a38cbf1880352365577bc29131421d8'), (584, 8, ('Attribute',), 'Constant', 1, 'd767cb6d1e6b4bee0b78413e5708adba66b369e75dbcb52f2be0633dd732795d'), (585, 8, ('Attribute',), 'List', 1, '37d46b01ca38d94f07a25c269f8428ddead8594855752aa483ca19e883d69d86'), (586, 8, ('Attribute', 'Attribute', 'Attribute', 'Attribute'), 'Constant', 4, '35945367bd91a58178fe74c301308b0a44623858d77359503d440b9fe3e60ae9'), (587, 8, ('Attribute',), 'List', 1, '7d92b09485c16f51cd3d50b3ce4b6a23bf87e2f837a5c8909e5b2d42eb0e65ad'), (588, 8, ('Attribute',), 'List', 1, '1527465e6e6b034a89ea5b5626c373fb9974728b62fbc7c7791f5e503b853ba5'), (595, 12, ('Name',), 'Call', 1, '375f0c86128559967bb8b3e97c07aa719f1ac14cf325ce647b26e1a21596e50e'), (608, 8, ('Name',), 'Call', 1, '1fd90966219b174b31ac5e1d27096665b1e8e7309a5e60911982e02eb6e21c83'), (609, 8, ('Name',), 'Dict', 1, '3da10642ef1e516f7da5a95a1a37c90e7856681693d5aa06fadd9cf3f81f83e6'), (625, 12, ('Subscript',), 'Call', 1, '8634ae8a5734ebd2059953d7fd0eff78c3ae2b2b6c854377f9f1c7f5975c57db')]
EXPECTED_DOC_ANCHORS = []
EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES = 0
EXPECTED_PARITY_GAP = 146


def plain_assignment_roots():
    tree = ast.parse(SCRIPT.read_text())
    roots = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            roots.append((node.lineno, node.col_offset,
                          tuple(type(t).__name__ for t in node.targets),
                          type(node.value).__name__, len(node.targets),
                          hashlib.sha256(
                              ast.dump(node).encode()).hexdigest()))
    return sorted(roots)


def doc_anchors():
    return re.findall(r"vision plain-assignment", DOC.read_text(),
                      flags=re.IGNORECASE)


def doc_plain_assignment_occurrences():
    return len(re.findall(r"plain-assignment", DOC.read_text(),
                          flags=re.IGNORECASE))


def test_vision_plain_assignment_count_exact():
    assert len(plain_assignment_roots()) == \
        EXPECTED_PLAIN_ASSIGNMENT_COUNT


def test_vision_plain_assignment_target_roots_exact():
    roots = {k: v for k, v in sorted(Counter(
        t for r in plain_assignment_roots() for t in r[2]).items())}
    assert roots == EXPECTED_TARGET_ROOTS


def test_vision_plain_assignment_value_roots_exact():
    roots = {k: v for k, v in sorted(
        Counter(r[3] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_VALUE_ROOTS


def test_vision_plain_assignment_target_count_roots_exact():
    roots = {str(k): v for k, v in sorted(
        Counter(r[4] for r in plain_assignment_roots()).items())}
    assert roots == EXPECTED_TARGET_COUNT_ROOTS


def test_vision_plain_assignment_roots_exact():
    assert plain_assignment_roots() == EXPECTED_PLAIN_ASSIGNMENT_ROOTS


def test_vision_doc_plain_assignment_anchors_exact():
    assert doc_anchors() == EXPECTED_DOC_ANCHORS


def test_vision_doc_plain_assignment_occurrences_exact():
    assert doc_plain_assignment_occurrences() == \
        EXPECTED_DOC_PLAIN_ASSIGNMENT_OCCURRENCES


def test_vision_plain_assignment_parity_gap_pinned():
    assert len(plain_assignment_roots()) - len(doc_anchors()) == \
        EXPECTED_PARITY_GAP
